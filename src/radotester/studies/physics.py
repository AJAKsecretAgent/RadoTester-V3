"""A fault diagnoser derived from the forward model, without training data.

To first order the node survey is linear in the errors of the machine:
``survey = J parameters + noise``. The background of a sound machine is then
normal with a covariance ``C`` that follows from the error budget, and each
fault of the catalogue adds a term that the catalogue itself describes: a
shift of the mean along known directions for most faults, a larger
covariance for the stale path calibration and for the registration noise.
The probability of a survey under each class is an integral over the size
of the fault and over the way it occurs, taken here on a grid, and the
class probabilities follow by Bayes' rule with equal priors.

Nothing is fitted to labelled surveys. What the diagnoser knows is what the
simulator knows: the geometry, the budget, the catalogue and its ranges.

Lengths in mm, angles in rad, detector coordinates in px.
"""

from collections.abc import Sequence
from dataclasses import dataclass, replace

import numpy as np
from scipy.linalg import cho_factor, cho_solve, solve_triangular
from scipy.special import logsumexp

from radotester.delivery import BeamAxis, fixed_beams
from radotester.diagnose.dataset import DataSource
from radotester.diagnose.survey import (
    IntArray,
    exact_survey,
    node_survey,
    survey_features,
)
from radotester.errors.faults import RAD_PER_MRAD, FaultsConfig
from radotester.errors.imaging import (
    ImagingError,
    LocalizationNoise,
    perturbed_cameras,
)
from radotester.errors.kinematic import KinematicError
from radotester.errors.state import MachineState
from radotester.imaging.localization import image_points
from radotester.kinematics.model import JOINT_COUNT
from radotester.montecarlo.budget import ErrorBudget
from radotester.room import Room
from radotester.simulation import Simulator
from radotester.transforms import FloatArray

CAMERA_COUNT = 2
SPACE = 3
TILT = 2
MISS = 2

# The parameters of the machine state, in the order of the columns of the
# Jacobian: name and number of each block.
BLOCKS: tuple[tuple[str, int], ...] = (
    ("encoder", JOINT_COUNT),
    ("link_length", JOINT_COUNT),
    ("link_twist", JOINT_COUNT),
    ("link_offset", JOINT_COUNT),
    ("tool_offset", SPACE),
    ("tool_tilt", TILT),
    ("camera_shift", CAMERA_COUNT * SPACE),
    ("camera_tilt", CAMERA_COUNT * SPACE),
    ("registration_bias", SPACE),
)
PARAMETER_COUNT = sum(size for _, size in BLOCKS)
ARM_BLOCKS = ("encoder", "link_length", "link_twist", "link_offset")

# Steps of the central differences behind the Jacobian, rad and mm.
ANGLE_STEP_RAD = 1e-5
LENGTH_STEP_MM = 1e-2
ANGLE_BLOCKS = ("encoder", "link_twist", "tool_tilt", "camera_tilt")


@dataclass(frozen=True)
class SurveyDesign:
    """What is read in addition to the node survey.

    Attributes
    ----------
    far_nodes
        Nodes whose radiation axis is read a second time, without image
        guidance, at a point beyond the target centre.
    far_offset_mm
        Distance of that point from the target centre along the planned
        axis of the node.
    alignment
        Whether the signed reading of the imager alignment check is added:
        where a pin at the room origin falls on each detector, less where
        it should, in px.
    """

    far_nodes: tuple[int, ...]
    far_offset_mm: float
    alignment: bool

    def extra_count(self, camera_count: int) -> int:
        """Return how many numbers the design adds to a survey."""
        return MISS * len(self.far_nodes) + MISS * camera_count * self.alignment


PLAIN = SurveyDesign((), 0.0, False)


def far_miss_mm(room: Room, state: MachineState, design: SurveyDesign) -> FloatArray:
    """Return where the radiation axis passes the far point of each far node.

    Shape (2 n_far,), mm: for each node of ``design.far_nodes`` the miss of
    its radiation axis, delivered without image guidance, from the point
    ``design.far_offset_mm`` beyond the target centre on the planned axis,
    along the x and the y axis of the beam's own source frame.
    """
    nodes = list(design.far_nodes)
    if not nodes:
        return np.zeros(0)
    nominal = MachineState.nominal(len(room.imaging.cameras))
    planned = fixed_beams(room, nominal, BeamAxis.RADIATION)[nodes]
    real = fixed_beams(room, state, BeamAxis.RADIATION)[nodes]
    point_mm = design.far_offset_mm * planned[:, :3, 2]
    miss: FloatArray = np.einsum(
        "nji,nj->ni", real[:, :3, :2], real[:, :3, 3] - point_mm
    ).reshape(-1)
    return miss


def alignment_px(room: Room, state: MachineState) -> FloatArray:
    """Return where a pin at the room origin falls, less where it should, px.

    Shape (2 n_cameras,): the detector coordinates of each camera in turn.
    """
    cameras = room.imaging.cameras
    pin_mm = np.zeros((1, SPACE))
    planned_px = image_points(cameras, pin_mm)[:, 0]
    real_px = image_points(perturbed_cameras(cameras, state.imaging), pin_mm)[:, 0]
    deviation: FloatArray = (real_px - planned_px).reshape(-1)
    return deviation


def extra_readings(
    room: Room,
    state: MachineState,
    design: SurveyDesign,
    measurement_noise_mm: float,
    rng: np.random.Generator | None,
) -> FloatArray:
    """Return the numbers that ``design`` adds to a survey of ``state``.

    The far misses in mm, then the alignment readings in px. With a
    generator the far misses carry the measurement noise of a miss and the
    alignment readings the detector noise of ``state``; without, neither.
    """
    far = far_miss_mm(room, state, design)
    if rng is not None:
        far = far + measurement_noise_mm * rng.standard_normal(far.shape)
    if not design.alignment:
        return far
    aligned = alignment_px(room, state)
    if rng is not None:
        aligned = aligned + state.imaging.pixel_noise_px * rng.standard_normal(
            aligned.shape
        )
    return np.concatenate([far, aligned])


def block_slice(name: str) -> slice:
    """Return where the block ``name`` sits in a parameter vector."""
    start = 0
    for block, size in BLOCKS:
        if block == name:
            return slice(start, start + size)
        start += size
    raise KeyError(name)


def state_of_parameters(parameters: FloatArray) -> MachineState:
    """Return the machine whose errors are ``parameters``, shape (44,), without noise.

    The path counts as calibrated on a perfect arm.
    """
    part = {name: parameters[block_slice(name)] for name, _ in BLOCKS}
    arm = KinematicError(
        part["encoder"],
        part["link_length"],
        part["link_twist"],
        part["link_offset"],
        part["tool_offset"],
        part["tool_tilt"],
    )
    imaging = ImagingError(
        part["camera_shift"].reshape(CAMERA_COUNT, SPACE),
        part["camera_tilt"].reshape(CAMERA_COUNT, SPACE),
        0.0,
        0.0,
        0.0,
        part["registration_bias"],
    )
    return MachineState(arm, KinematicError.none(), imaging)


def zero_noise(simulator: Simulator) -> LocalizationNoise:
    """Return localisation draws that are all zero, one acquisition per node."""
    model = simulator.room.imaging
    count = len(simulator.room.nodes)
    images = (count, len(model.cameras), len(model.fiducials_mm), MISS)
    return LocalizationNoise(
        np.zeros(images), np.zeros((count, SPACE)), np.zeros((count, SPACE))
    )


def survey_jacobian(simulator: Simulator, design: SurveyDesign = PLAIN) -> FloatArray:
    """Return the derivative of the noise-free survey by every parameter.

    Shape (n_features, 44), mm per rad or mm per mm (px for the alignment
    readings), by central differences about the error-free machine. The
    numbers that ``design`` adds follow those of the node survey.
    """
    noise = zero_noise(simulator)
    steps = np.concatenate(
        [
            np.full(size, ANGLE_STEP_RAD if name in ANGLE_BLOCKS else LENGTH_STEP_MM)
            for name, size in BLOCKS
        ]
    )
    columns = []
    for index, step in enumerate(steps):
        sides = []
        for sign in (1.0, -1.0):
            parameters = np.zeros(PARAMETER_COUNT)
            parameters[index] = sign * step
            state = state_of_parameters(parameters)
            survey = exact_survey(simulator.room, state, noise)
            extra = extra_readings(simulator.room, state, design, 0.0, None)
            sides.append(np.concatenate([survey_features(survey), extra]))
        columns.append((sides[0] - sides[1]) / (2.0 * step))
    return np.array(columns).T


def budget_variances(budget: ErrorBudget) -> FloatArray:
    """Return the variance of every parameter on a sound machine, shape (44,)."""
    sigma = {
        "encoder": budget.encoder_offset_rad,
        "link_length": budget.link_length_mm,
        "link_twist": budget.link_twist_rad,
        "link_offset": budget.link_offset_mm,
        "tool_offset": budget.tool_offset_mm,
        "tool_tilt": budget.tool_tilt_rad,
        "camera_shift": budget.camera_shift_mm,
        "camera_tilt": budget.camera_tilt_rad,
        "registration_bias": 0.0,
    }
    return np.concatenate([np.full(size, sigma[name] ** 2) for name, size in BLOCKS])


def noise_covariance(
    source: DataSource,
    draws: int,
    rng: np.random.Generator,
    design: SurveyDesign = PLAIN,
) -> FloatArray:
    """Return the covariance of the noise of a survey, shape (n, n), mm squared.

    Estimated from ``draws`` surveys of a machine that has the noise of the
    budget and of the measurement and no other error. The acquisitions of
    different nodes are independent, so only the block of each node (beam
    and laser miss), the block of the stereo gaps and the variance of each
    number that ``design`` adds are kept.
    """
    simulator = source.simulator
    budget = source.budget
    nominal = MachineState.nominal(len(simulator.room.imaging.cameras))
    noisy = replace(
        nominal,
        imaging=replace(
            nominal.imaging,
            pixel_noise_px=budget.pixel_noise_px,
            registration_noise_mm=budget.registration_noise_mm,
            registration_noise_rad=budget.registration_noise_rad,
        ),
    )
    rows = np.array(
        [
            np.concatenate(
                [
                    survey_features(
                        node_survey(
                            simulator.room,
                            noisy,
                            simulator.draw_noise(rng),
                            source.measurement_noise_mm,
                            rng,
                        )
                    ),
                    extra_readings(
                        simulator.room,
                        noisy,
                        design,
                        source.measurement_noise_mm,
                        rng,
                    ),
                ]
            )
            for _ in range(draws)
        ]
    )
    full = np.cov(rows, rowvar=False)
    layout = source.layout
    kept = np.zeros_like(full)
    per_node = 2 * MISS
    node_count = len(simulator.room.nodes)
    for node in range(node_count):
        block = slice(per_node * node, per_node * (node + 1))
        kept[block, block] = full[block, block]
    gaps = slice(per_node * node_count, layout.size)
    kept[gaps, gaps] = full[gaps, gaps]
    extras = np.arange(layout.size, full.shape[0])
    kept[extras, extras] = full[extras, extras]
    return kept


def _fractions(lower: float, count: int) -> FloatArray:
    """Return ``count`` evenly spaced fractions that tile ``lower`` to one."""
    edges = np.linspace(lower, 1.0, count + 1)
    middles: FloatArray = (edges[:-1] + edges[1:]) / 2.0
    return middles


def _circle(count: int) -> FloatArray:
    """Return ``count`` unit vectors evenly spread on a circle, shape (count, 2)."""
    angles = 2.0 * np.pi * np.arange(count) / count
    return np.stack([np.cos(angles), np.sin(angles)], axis=1)


def _sphere(count: int) -> FloatArray:
    """Return ``count`` unit vectors spread on a sphere by a spiral, (count, 3)."""
    index = np.arange(count) + 0.5
    polar = np.arccos(1.0 - 2.0 * index / count)
    azimuth = np.pi * (1.0 + np.sqrt(5.0)) * index
    return np.stack(
        [
            np.sin(polar) * np.cos(azimuth),
            np.sin(polar) * np.sin(azimuth),
            np.cos(polar),
        ],
        axis=1,
    )


@dataclass(frozen=True, eq=False)
class Shift:
    """A fault that shifts the mean of the survey: where, and how it can occur.

    Attributes
    ----------
    basis
        Columns of the parameter space that the fault moves, shape (44, p).
    coefficients
        The ways the fault can occur, each a vector along ``basis`` at one
        size, shape (n, p); all equally likely.
    """

    basis: FloatArray
    coefficients: FloatArray


@dataclass(frozen=True, eq=False)
class Spread:
    """A fault that widens the covariance of the survey.

    Attributes
    ----------
    basis
        Columns of the parameter space along which the machine gains a
        normal deviation of unit variance at size one, shape (44, p);
        ``None`` for a deviation of the beam misses themselves, the same
        variance on every component.
    variances
        The variance that each equally likely size of the fault adds.
    """

    basis: FloatArray | None
    variances: FloatArray


Component = Shift | Spread


@dataclass(frozen=True)
class Grids:
    """How finely the size of a fault and the way it occurs are integrated.

    Attributes
    ----------
    sizes
        Number of sizes between the smallest and the largest of a fault.
    circle, sphere
        Number of directions in a plane and in space.
    """

    sizes: int
    circle: int
    sphere: int


def _unit(indices: Sequence[int]) -> FloatArray:
    """Return the columns of the identity of the parameter space at ``indices``."""
    basis: FloatArray = np.eye(PARAMETER_COUNT)[:, list(indices)]
    return basis


def _scaled(directions: FloatArray, sizes: FloatArray) -> FloatArray:
    """Return every direction at every size, shape (n_sizes * n_directions, p)."""
    return (sizes[:, None, None] * directions[None]).reshape(-1, directions.shape[1])


def class_components(
    source: DataSource, faults: FaultsConfig, grids: Grids
) -> tuple[tuple[Component, ...], ...]:
    """Return what each class of ``source`` does to the survey, 'no fault' first.

    Each class is a tuple of equally likely components: one per camera for a
    fault of one camera, one per link dimension for the change of a link.
    The sizes of a fault are spread evenly between the lower fraction of
    ``source`` and one, times its largest magnitude, as the data sets draw
    them.
    """
    arm = source.simulator.room.arm
    fractions = _fractions(source.lower_fraction, grids.sizes)
    signs = np.array([[1.0], [-1.0]])
    circle, sphere = _circle(grids.circle), _sphere(grids.sphere)
    start = {name: block_slice(name).start for name, _ in BLOCKS}

    def sizes(maximum: float, unit: float = 1.0) -> FloatArray:
        scaled: FloatArray = fractions * maximum * unit
        return scaled

    encoder = sizes(faults.encoder_offset.max_mrad, RAD_PER_MRAD)
    classes: list[tuple[Component, ...]] = [()]
    classes += [
        (Shift(_unit([start["encoder"] + joint]), _scaled(signs, encoder)),)
        for joint in range(JOINT_COUNT)
    ]
    growth = np.zeros((PARAMETER_COUNT, 1))
    growth[block_slice("link_length"), 0] = arm.a_mm
    growth[block_slice("link_offset"), 0] = arm.d_mm
    thermal = faults.thermal_expansion
    kelvin = sizes(thermal.max_kelvin, thermal.expansion_per_kelvin)
    classes.append((Shift(growth, kelvin[:, None]),))
    dimensions = np.concatenate([arm.a_mm, arm.d_mm])
    link_sizes = _scaled(signs, sizes(faults.link_length.max_mm))
    classes.append(
        tuple(
            Shift(_unit([start["link_length"] + int(index)]), link_sizes)
            if index < JOINT_COUNT
            else Shift(
                _unit([start["link_offset"] + int(index) - JOINT_COUNT]), link_sizes
            )
            for index in np.flatnonzero(dimensions)
        )
    )
    in_plane = [start["tool_offset"], start["tool_offset"] + 1]
    classes.append(
        (Shift(_unit(in_plane), _scaled(circle, sizes(faults.tool_offset.max_mm))),)
    )
    tilt = range(start["tool_tilt"], start["tool_tilt"] + TILT)
    tilt_sizes = sizes(faults.tool_tilt.max_mrad, RAD_PER_MRAD)
    classes.append((Shift(_unit(tilt), _scaled(circle, tilt_sizes)),))
    as_built = faults.stale_calibration.as_built
    deviation = np.zeros(PARAMETER_COUNT)
    deviation[block_slice("encoder")] = as_built.encoder_offset_mrad * RAD_PER_MRAD
    deviation[block_slice("link_length")] = as_built.link_dimension_mm
    deviation[block_slice("link_twist")] = as_built.link_twist_mrad * RAD_PER_MRAD
    deviation[block_slice("link_offset")] = as_built.link_dimension_mm
    arm_columns = np.flatnonzero(deviation)
    stale = np.diag(deviation)[:, arm_columns]
    classes.append((Spread(stale, sizes(faults.stale_calibration.max_fraction) ** 2),))
    for block, one, both in (
        (
            "camera_shift",
            faults.imager_shift_one.max_mm,
            faults.imager_shift_both.max_mm,
        ),
        (
            "camera_tilt",
            faults.imager_tilt_one.max_mrad * RAD_PER_MRAD,
            faults.imager_tilt_both.max_mrad * RAD_PER_MRAD,
        ),
    ):
        cameras = [
            _unit(
                range(
                    start[block] + SPACE * camera, start[block] + SPACE * (camera + 1)
                )
            )
            for camera in range(CAMERA_COUNT)
        ]
        classes.append(
            tuple(Shift(camera, _scaled(sphere, sizes(one))) for camera in cameras)
        )
        classes.append((Shift(sum(cameras), _scaled(sphere, sizes(both))),))  # type: ignore[arg-type]
    classes.append((Spread(None, sizes(faults.registration_noise.max_mm) ** 2),))
    bias = range(start["registration_bias"], start["registration_bias"] + SPACE)
    classes.append(
        (Shift(_unit(bias), _scaled(sphere, sizes(faults.registration_bias.max_mm))),)
    )
    return tuple(classes)


@dataclass(frozen=True, eq=False)
class PhysicsDiagnoser:
    """Everything needed to turn a survey into class probabilities.

    Attributes
    ----------
    jacobian
        Derivative of the survey by the parameters, shape (n_features, 44).
    covariance
        Covariance of the survey of a sound machine, shape (n, n), mm squared.
    classes
        What each class does to the survey, 'no fault' first.
    beam_columns
        Where the components of the beam misses sit in a survey.
    measured_columns
        Where the numbers that carry the measurement noise of a miss sit in
        a survey: one where they do, zero elsewhere.
    measurement_noise_mm
        Standard deviation of that noise as the covariance holds it.
    """

    jacobian: FloatArray
    covariance: FloatArray
    classes: tuple[tuple[Component, ...], ...]
    beam_columns: FloatArray
    measured_columns: FloatArray
    measurement_noise_mm: float

    def reduced(self, columns: IntArray) -> "PhysicsDiagnoser":
        """Return the diagnoser of the survey reduced to ``columns``."""
        return replace(
            self,
            jacobian=self.jacobian[columns],
            covariance=self.covariance[np.ix_(columns, columns)],
            beam_columns=self.beam_columns[columns],
            measured_columns=self.measured_columns[columns],
        )

    def with_noise(self, factor: float) -> "PhysicsDiagnoser":
        """Return the diagnoser for a measurement noise ``factor`` times as large."""
        added = (factor**2 - 1.0) * self.measurement_noise_mm**2
        return replace(
            self,
            covariance=self.covariance + np.diag(added * self.measured_columns),
            measurement_noise_mm=factor * self.measurement_noise_mm,
        )


def physics_diagnoser(  # noqa: PLR0913, PLR0917
    source: DataSource,
    faults: FaultsConfig,
    grids: Grids,
    noise_draws: int,
    rng: np.random.Generator,
    design: SurveyDesign = PLAIN,
) -> PhysicsDiagnoser:
    """Return the diagnoser of the surveys that ``source`` draws.

    With a ``design`` the surveys carry its additional numbers after those
    of the node survey.
    """
    jacobian = survey_jacobian(source.simulator, design)
    background = (jacobian * budget_variances(source.budget)) @ jacobian.T
    covariance = background + noise_covariance(source, noise_draws, rng, design)
    node_count = len(source.simulator.room.nodes)
    per_node = 2 * MISS
    beam = np.zeros(jacobian.shape[0])
    for node in range(node_count):
        beam[per_node * node : per_node * node + MISS] = 1.0
    measured = np.zeros(jacobian.shape[0])
    measured[: per_node * node_count] = 1.0
    far = slice(source.layout.size, source.layout.size + MISS * len(design.far_nodes))
    measured[far] = 1.0
    return PhysicsDiagnoser(
        jacobian,
        covariance,
        class_components(source, faults, grids),
        beam,
        measured,
        source.measurement_noise_mm,
    )


def _log_normal(quadratic: FloatArray, log_determinant: float, size: int) -> FloatArray:
    """Return the log density of a normal from its quadratic form and determinant."""
    density: FloatArray = -0.5 * (
        quadratic + log_determinant + size * np.log(2.0 * np.pi)
    )
    return density


def _log_mean(values: FloatArray) -> FloatArray:
    """Return the log of the mean of ``exp(values)`` over the last axis."""
    mean: FloatArray = logsumexp(values, axis=-1) - np.log(values.shape[-1])
    return mean


def log_evidence(diagnoser: PhysicsDiagnoser, features_mm: FloatArray) -> FloatArray:
    """Return the log probability density of each survey under each class.

    ``features_mm`` has shape (n, n_features); the result has shape (n,
    n_classes).
    """
    size = features_mm.shape[1]
    factor = np.asarray(np.linalg.cholesky(diagnoser.covariance), dtype=np.float64)
    log_determinant = 2.0 * float(np.sum(np.log(np.diag(factor))))
    white = solve_triangular(factor, features_mm.T, lower=True).T
    base = np.sum(white**2, axis=1)
    columns = []
    for components in diagnoser.classes:
        if not components:
            columns.append(_log_normal(base, log_determinant, size))
            continue
        parts = []
        for component in components:
            if isinstance(component, Shift):
                moved = solve_triangular(
                    factor, diagnoser.jacobian @ component.basis, lower=True
                )
                projected = white @ moved
                gram = moved.T @ moved
                theta = component.coefficients
                own = np.einsum("gi,ij,gj->g", theta, gram, theta)
                quadratic = base[:, None] - 2.0 * projected @ theta.T + own[None]
                parts.append(_log_mean(_log_normal(quadratic, log_determinant, size)))
            else:
                parts.append(
                    _spread_evidence(diagnoser, component, features_mm, white, factor)
                )
        columns.append(_log_mean(np.stack(parts, axis=1)))
    return np.stack(columns, axis=1)


def _spread_evidence(
    diagnoser: PhysicsDiagnoser,
    component: Spread,
    features_mm: FloatArray,
    white: FloatArray,
    factor: FloatArray,
) -> FloatArray:
    """Return the log density of each survey under a fault that adds covariance."""
    size = features_mm.shape[1]
    per_size = []
    if component.basis is None:
        for variance in component.variances:
            widened = diagnoser.covariance + np.diag(variance * diagnoser.beam_columns)
            wide = cho_factor(widened, lower=True)
            quadratic = np.sum(features_mm * cho_solve(wide, features_mm.T).T, axis=1)
            log_determinant = 2.0 * float(np.sum(np.log(np.diag(wide[0]))))
            per_size.append(_log_normal(quadratic, log_determinant, size))
        return _log_mean(np.stack(per_size, axis=1))
    base_determinant = 2.0 * float(np.sum(np.log(np.diag(factor))))
    base = np.sum(white**2, axis=1)
    moved = solve_triangular(factor, diagnoser.jacobian @ component.basis, lower=True)
    projected = white @ moved
    gram = moved.T @ moved
    identity = np.eye(gram.shape[0])
    for variance in component.variances:
        inner = identity / variance + gram
        solved = np.linalg.solve(inner, projected.T).T
        quadratic = base - np.sum(projected * solved, axis=1)
        _, extra = np.linalg.slogdet(identity + variance * gram)
        per_size.append(_log_normal(quadratic, base_determinant + float(extra), size))
    return _log_mean(np.stack(per_size, axis=1))


def evidence_at_unknown_noise(
    diagnoser: PhysicsDiagnoser, features_mm: FloatArray, factors: Sequence[float]
) -> tuple[FloatArray, FloatArray]:
    """Return the log evidence of each survey at the noise that fits it best.

    The measurement noise of a survey is taken to be one of ``factors``
    times that of the diagnoser. For each survey the factor is the one
    under which the catalogue as a whole, classes equally likely, gives the
    survey the largest probability density.

    Returns
    -------
    The log density under each class at the chosen factor, shape (n,
    n_classes), and the chosen factor of each survey, shape (n,).
    """
    stacked = np.stack(
        [log_evidence(diagnoser.with_noise(factor), features_mm) for factor in factors]
    )
    chosen = np.argmax(logsumexp(stacked, axis=2), axis=0)
    evidence: FloatArray = stacked[chosen, np.arange(len(features_mm))]
    return evidence, np.asarray(factors, dtype=float)[chosen]


def class_probabilities(
    diagnoser: PhysicsDiagnoser, features_mm: FloatArray
) -> FloatArray:
    """Return the probability of each class for each survey, classes equally likely.

    Shape (n, n_classes); every row sums to one.
    """
    evidence = log_evidence(diagnoser, features_mm)
    posterior: FloatArray = np.exp(
        evidence - logsumexp(evidence, axis=1, keepdims=True)
    )
    return posterior
