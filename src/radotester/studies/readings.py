"""Raw readings of every QA test on simulated machines with and without faults.

The coverage analysis of ``radotester.coverage`` keeps what each test said:
pass or fail. This module keeps what each test read, so that one run can be
judged afterwards against any set of tolerances, and so that a test can be
scored by how well its reading separates faulty machines from sound ones.

A trial is one machine drawn from the error budget with the noise of one run
of the suite, as in ``radotester.coverage.detection``; trial t draws the same
machine and the same noise here as there for the same root seed. A condition
is a set of faults, each at one magnitude, put on that machine together: none
for the sound machine, one for a single fault, two for a compound fault.

Two errors of a real end-to-end test that the delivery chain does not hold
are added here, both drawn once per trial from a stream of their own. The
planning error is a constant offset of the target as the plan knows it from
where it is; it is part of the machine of the trial and reaches every test
that delivers under image guidance. The film reading error is added to the
end-to-end offset when the readings are judged, not here: this module keeps
its unit-variance draws.

Lengths in mm, angles in rad, detector coordinates in px.
"""

from collections.abc import Sequence
from contextlib import suppress
from dataclasses import dataclass, replace
from enum import IntEnum

import numpy as np

from radotester.delivery import BeamAxis, axis_miss_mm, fixed_beams, tracked_beams
from radotester.dose.e2e import SPACE_DIMENSIONS, measure_e2e
from radotester.dose.film import film_dose
from radotester.dose.volume import target_coverage
from radotester.errors.faults import Fault, apply
from radotester.errors.sources import ErrorSource
from radotester.errors.state import MachineState
from radotester.montecarlo.budget import ErrorBudget, draw_error_sample, machine_state
from radotester.montecarlo.parallel import RunSettings, map_chunks
from radotester.qa.checks import (
    QAProgram,
    SuiteNoise,
    ball_target_check,
    ball_target_offset_mm,
    draw_suite_noise,
    imager_alignment_check,
    laser_coincidence_check,
)
from radotester.qa.gamma import GammaCriteria, gamma_index, gamma_pass_percent
from radotester.simulation import planned_target_pose
from radotester.transforms import FloatArray, freeze_fields

# Streams of random numbers of one trial. The first two are those of
# ``radotester.coverage.detection``: the machine and its noise, then one
# stream per fault. The stream of the planning and film reading errors lies
# beyond any fault of a catalogue.
BACKGROUND_STREAM = 0
FIRST_FAULT_STREAM = 1
MEASUREMENT_STREAM = 10_000

# One fault of a condition: its place in the faults of the study and its
# magnitude in the unit the fault names.
FaultAt = tuple[int, float]
Condition = tuple[FaultAt, ...]


class Reading(IntEnum):
    """What is read on one machine, in the order of the columns of a table.

    The gamma passing rates follow these columns, one per set of criteria.
    """

    BALL_TARGET_MM = 0
    E2E_X_MM = 1
    E2E_Y_MM = 2
    E2E_Z_MM = 3
    BLUR_MM = 4
    LASER_MM = 5
    PATH_MAX_MM = 6
    PATH_RMS_MM = 7
    PATH_MEAN_MM = 8
    ALIGNMENT_PX = 9
    COVERAGE = 10
    FILM_DRAW_X = 11
    FILM_DRAW_Y = 12
    FILM_DRAW_Z = 13


FIRST_GAMMA_COLUMN = len(Reading)
E2E_COLUMNS = (Reading.E2E_X_MM, Reading.E2E_Y_MM, Reading.E2E_Z_MM)
FILM_DRAW_COLUMNS = (Reading.FILM_DRAW_X, Reading.FILM_DRAW_Y, Reading.FILM_DRAW_Z)


@dataclass(frozen=True, eq=False)
class ReadingsStudy:
    """What every trial of a readings study is run with.

    Attributes
    ----------
    program
        The simulator and the QA tests; its tolerances are not applied here.
    budget
        Standard deviations (mm, rad, px) of the machine the faults are put
        on.
    faults
        The faults that the conditions name by their place here. The way
        fault i occurs in a trial is drawn from stream i of that trial.
    conditions
        The sets of faults read in every trial, in the order of the rows of
        the table of a trial.
    gammas
        Criteria of each gamma comparison read, in the order of its columns.
    planning_sigma_mm
        Standard deviation per axis of the planning error: a constant offset
        of the target as the plan knows it from where it is, room frame.
    coverage_threshold
        Absolute dose, in the unit of the beam weights, that a point of the
        ball target must reach to count as covered.
    root_seed
        Seed of every random draw: trial t depends on it and on t alone.

    Raises
    ------
    ValueError
        If a condition names a fault that is not in ``faults`` or a
        magnitude that is not positive, or the planning error is negative.
    """

    program: QAProgram
    budget: ErrorBudget
    faults: tuple[Fault, ...]
    conditions: tuple[Condition, ...]
    gammas: tuple[GammaCriteria, ...]
    planning_sigma_mm: float
    coverage_threshold: float
    root_seed: int

    def __post_init__(self) -> None:
        """Check the conditions against the faults, and the planning error."""
        for condition in self.conditions:
            for fault, magnitude in condition:
                if not 0 <= fault < len(self.faults) or not magnitude > 0.0:
                    raise ValueError(
                        f"condition {condition}: expected a fault of the study "
                        "at a positive magnitude"
                    )
        if not self.planning_sigma_mm >= 0.0:
            raise ValueError(
                "planning_sigma_mm must be zero or positive, got "
                f"{self.planning_sigma_mm}"
            )

    @property
    def column_count(self) -> int:
        """Number of columns of a table: the readings, then the gamma rates."""
        return FIRST_GAMMA_COLUMN + len(self.gammas)


def single_fault_conditions(
    faults: Sequence[Fault], steps: int
) -> tuple[Condition, ...]:
    """Return the sound machine, then every fault at every step of its range.

    Each fault is read at ``steps`` evenly spaced magnitudes that end at its
    largest magnitude of interest, in the order of ``faults``; the first
    condition is the machine without a fault.
    """
    grid = [()] + [
        ((fault, faults[fault].max_magnitude * step / steps),)
        for fault in range(len(faults))
        for step in range(1, steps + 1)
    ]
    return tuple(grid)


def _stream(study: ReadingsStudy, index: int, stream: int) -> np.random.Generator:
    """Return the generator of one stream of trial ``index``, freshly seeded."""
    seed = np.random.SeedSequence(study.root_seed, spawn_key=(index, stream))
    return np.random.default_rng(seed)


@dataclass(frozen=True, eq=False)
class ReadingsTrial:
    """One trial: a machine without any fault and one run of the suite on it.

    Attributes
    ----------
    background
        The machine drawn from the error budget, with its planning error.
    noise
        Unit-variance draws of one run of the suite.
    baseline_offset_mm
        Offset of the ball-target check on ``background``, measured with
        noise draws of its own as on an earlier day, shape (3,), mm.
    film_draw
        Unit-variance draws of the film reading error of the end-to-end
        test, one per axis of the target frame, shape (3,).
    """

    background: MachineState
    noise: SuiteNoise
    baseline_offset_mm: FloatArray
    film_draw: FloatArray

    def __post_init__(self) -> None:
        """Freeze the arrays and check their shapes."""
        shape = (SPACE_DIMENSIONS,)
        freeze_fields(self, dict.fromkeys(("baseline_offset_mm", "film_draw"), shape))


def draw_readings_trial(study: ReadingsStudy, index: int) -> ReadingsTrial:
    """Return trial ``index`` of ``study``; it depends on the root seed and the index.

    The machine and the noise are those of
    ``radotester.coverage.detection.draw_trial`` for the same seed; the
    planning error is added to the registration bias of that machine.

    Raises
    ------
    ValueError
        If the target cannot be localised on the machine without a fault.
    """
    program = study.program
    rng = _stream(study, index, BACKGROUND_STREAM)
    sample = draw_error_sample(rng, program.simulator)
    machine = machine_state(sample, study.budget, tuple(ErrorSource))
    noise = draw_suite_noise(program, rng)
    measurement = _stream(study, index, MEASUREMENT_STREAM)
    planning_mm = study.planning_sigma_mm * measurement.standard_normal(
        SPACE_DIMENSIONS
    )
    film_draw = measurement.standard_normal(SPACE_DIMENSIONS)
    imaging = replace(
        machine.imaging,
        registration_bias_mm=machine.imaging.registration_bias_mm + planning_mm,
    )
    background = replace(machine, imaging=imaging)
    baseline_offset_mm = ball_target_offset_mm(program, background, sample.noise)
    return ReadingsTrial(background, noise, baseline_offset_mm, film_draw)


def condition_state(
    study: ReadingsStudy, index: int, trial: ReadingsTrial, condition: Condition
) -> MachineState:
    """Return the machine of a trial with the faults of ``condition`` added.

    The faults are added in the order of the condition. The way each occurs
    is drawn from that fault's own stream of the trial, so a fault occurs in
    the same way in every condition of a trial that holds it.
    """
    state = trial.background
    for fault, magnitude in condition:
        rng = _stream(study, index, FIRST_FAULT_STREAM + fault)
        state = apply(study.faults[fault], state, magnitude, rng)
    return state


def _film_free_readings(
    study: ReadingsStudy, trial: ReadingsTrial, state: MachineState, row: FloatArray
) -> None:
    """Write the readings that need no film into ``row``; unreadable ones stay NaN."""
    program = study.program
    with suppress(ValueError):
        row[Reading.BALL_TARGET_MM] = ball_target_check(
            program, state, trial.noise.ball_target, trial.baseline_offset_mm
        ).value
    row[Reading.LASER_MM] = laser_coincidence_check(program, state).value
    laser = fixed_beams(program.simulator.room, state, BeamAxis.LASER)
    miss_mm = np.linalg.norm(axis_miss_mm(laser), axis=1)
    row[Reading.PATH_MAX_MM] = np.max(miss_mm)
    row[Reading.PATH_RMS_MM] = np.sqrt(np.mean(miss_mm**2))
    row[Reading.PATH_MEAN_MM] = np.mean(miss_mm)
    with suppress(ValueError):
        row[Reading.ALIGNMENT_PX] = imager_alignment_check(
            program, state, trial.noise.alignment
        ).value


def _film_readings(
    study: ReadingsStudy, trial: ReadingsTrial, state: MachineState, row: FloatArray
) -> None:
    """Write the readings of one film delivery into ``row``; others stay NaN."""
    simulator = study.program.simulator
    dose = simulator.dose
    try:
        T_target_source = tracked_beams(
            simulator.room, state, planned_target_pose(), trial.noise.delivery
        )
        films = tuple(
            film_dose(dose.beam, T_target_source, simulator.weights, film)
            for film in dose.films
        )
        row[Reading.COVERAGE] = target_coverage(
            dose.beam,
            T_target_source,
            simulator.weights,
            dose.ball,
            study.coverage_threshold,
        )
    except ValueError:
        return
    for column, criteria in enumerate(study.gammas, start=FIRST_GAMMA_COLUMN):
        row[column] = gamma_pass_percent(
            [
                gamma_index(planned, delivered, film.pixel_mm, criteria)
                for film, planned, delivered in zip(
                    dose.films, simulator.planned_films, films, strict=True
                )
            ]
        )
    try:
        measured = measure_e2e(dose.films, simulator.planned_films, films, dose.metric)
    except ValueError:
        return
    row[list(E2E_COLUMNS)] = measured.offset_mm
    row[Reading.BLUR_MM] = measured.penumbra_mm


def trial_readings(study: ReadingsStudy, index: int) -> FloatArray:
    """Return the readings of every condition of ``study`` in trial ``index``.

    Shape (n_conditions, n_columns): the columns of ``Reading``, then one
    gamma passing rate in per cent per set of criteria. A reading that cannot
    be taken is NaN. The film draws are the same in every row.

    Raises
    ------
    ValueError
        As ``draw_readings_trial``.
    """
    trial = draw_readings_trial(study, index)
    table = np.full((len(study.conditions), study.column_count), np.nan)
    table[:, list(FILM_DRAW_COLUMNS)] = trial.film_draw
    for row, condition in zip(table, study.conditions, strict=True):
        state = condition_state(study, index, trial, condition)
        _film_free_readings(study, trial, state, row)
        _film_readings(study, trial, state, row)
    return table


def _readings_of_chunk(study: ReadingsStudy, indices: Sequence[int]) -> FloatArray:
    """Return ``trial_readings`` of every trial of a chunk, stacked in its order."""
    return np.stack([trial_readings(study, index) for index in indices])


def readings_table(study: ReadingsStudy, trials: int, run: RunSettings) -> FloatArray:
    """Return the readings of trials 0 to ``trials`` - 1 of ``study``.

    Shape (trials, n_conditions, n_columns), as ``trial_readings`` returns
    each trial. The table is the same, bit for bit, whatever ``run`` is.

    Raises
    ------
    ValueError
        As ``draw_readings_trial``.
    """
    empty = np.empty((0, len(study.conditions), study.column_count))
    chunks = map_chunks(_readings_of_chunk, study, range(trials), run)
    table: FloatArray = np.concatenate([empty, *chunks])
    return table
