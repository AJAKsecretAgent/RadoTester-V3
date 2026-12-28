"""Which faults a node survey can tell apart, from the linear model alone.

A survey answers ``survey = J parameters + noise``. Two questions follow
without any simulation of faulty machines. How many directions of the
parameter space does the survey see at all: the rank of ``J``. And how
alike are the marks that two faults leave: the angle between the spaces
their marks span, measured in the metric of the noise. Faults whose marks
are nearly parallel cannot be told apart by any diagnoser, however it is
built, and the angle says so before one is trained.

Lengths in mm, angles in rad.
"""

from dataclasses import dataclass

import numpy as np
from scipy.linalg import solve_triangular

from radotester.studies.physics import BLOCKS, PhysicsDiagnoser, Shift, block_slice
from radotester.transforms import FloatArray

# Singular values below this fraction of the largest count as zero.
RANK_TOLERANCE = 1e-8


@dataclass(frozen=True, eq=False)
class Observability:
    """What the survey sees of the parameters of the machine.

    Attributes
    ----------
    rank
        Number of independent directions of the parameter space that move
        the survey.
    parameter_count
        Number of parameters.
    singular_values
        Singular values of the Jacobian in the metric of the noise,
        largest first; each is the signal-to-noise ratio of one direction
        per unit of parameter.
    block_ranks
        Rank of the columns of each block of parameters taken alone.
    """

    rank: int
    parameter_count: int
    singular_values: FloatArray
    block_ranks: dict[str, int]


def whitened(diagnoser: PhysicsDiagnoser, columns: FloatArray) -> FloatArray:
    """Return ``columns`` of the survey space in units of the survey's spread."""
    factor = np.linalg.cholesky(diagnoser.covariance)
    white: FloatArray = solve_triangular(factor, columns, lower=True)
    return white


def _singular_values(matrix: FloatArray) -> FloatArray:
    """Return the singular values of ``matrix``, largest first."""
    return np.asarray(np.linalg.svd(matrix, compute_uv=False), dtype=np.float64)


def _rank(values: FloatArray) -> int:
    """Return how many of the singular ``values`` are above the tolerance."""
    if values.size == 0:
        return 0
    return int(np.sum(values > RANK_TOLERANCE * values[0]))


def observability(diagnoser: PhysicsDiagnoser) -> Observability:
    """Return the rank of the survey and of each block of parameters."""
    white = whitened(diagnoser, diagnoser.jacobian)
    values = _singular_values(white)
    blocks = {
        name: _rank(_singular_values(white[:, block_slice(name)])) for name, _ in BLOCKS
    }
    return Observability(_rank(values), white.shape[1], values, blocks)


def class_marks(diagnoser: PhysicsDiagnoser) -> tuple[tuple[FloatArray, ...], ...]:
    """Return the whitened marks of every class that shifts the mean.

    One entry per class, in the order of the diagnoser; each holds one
    matrix per equally likely component, shape (n_features, p), whose
    columns span the marks the component can leave. Classes that only
    widen the covariance have no mark and an empty entry.
    """
    marks = []
    for components in diagnoser.classes:
        marks.append(
            tuple(
                whitened(diagnoser, diagnoser.jacobian @ component.basis)
                for component in components
                if isinstance(component, Shift)
            )
        )
    return tuple(marks)


def _orthonormal(columns: FloatArray) -> FloatArray:
    """Return an orthonormal basis of the space that ``columns`` span."""
    left, values, _ = np.linalg.svd(columns, full_matrices=False)
    basis: FloatArray = left[:, : _rank(values)]
    return basis


def _angles(one: FloatArray, other: FloatArray) -> FloatArray:
    """Return the principal angles between two orthonormal bases, smallest first."""
    cosines = np.linalg.svd(one.T @ other, compute_uv=False)
    angles: FloatArray = np.arccos(np.clip(cosines, -1.0, 1.0))
    return angles


def principal_angles_rad(
    diagnoser: PhysicsDiagnoser,
) -> tuple[FloatArray, FloatArray]:
    """Return the smallest and the largest angle between the marks of two classes.

    Each of shape (n_classes, n_classes), rad, in the metric of the
    survey's spread. A smallest angle of zero says the two faults can leave
    the same mark; a largest angle of zero says every mark of the one is a
    mark of the other, so that only their sizes can tell them apart. For
    classes that occur in several ways, the closest two ways count. NaN
    where either class has no mark, and on the diagonal.
    """
    marks = tuple(
        tuple(_orthonormal(mark) for mark in ways) for ways in class_marks(diagnoser)
    )
    count = len(marks)
    smallest = np.full((count, count), np.nan)
    largest = np.full((count, count), np.nan)
    for first in range(count):
        for second in range(first + 1, count):
            pairs = [
                _angles(one, other) for one in marks[first] for other in marks[second]
            ]
            if pairs:
                closest = min(pairs, key=lambda angles: float(angles[0]))
                smallest[first, second] = smallest[second, first] = closest[0]
                largest[first, second] = largest[second, first] = closest[-1]
    return smallest, largest


def unmatched_shares(diagnoser: PhysicsDiagnoser) -> FloatArray:
    """Return how much of a typical mark of one fault another fault cannot leave.

    Shape (n_classes, n_classes), entry (i, j): the median, over the sizes
    and ways of fault i on its grid, of the part of its mark that lies
    outside every mark fault j can leave, as a share of the length of the
    mark. Zero says fault j can imitate fault i exactly; one says they have
    nothing in common. NaN where either class has no mark, and on the
    diagonal.
    """
    marks = class_marks(diagnoser)
    count = len(marks)
    shares = np.full((count, count), np.nan)
    for first in range(count):
        ways = [
            mark @ component.coefficients.T
            for mark, component in zip(
                marks[first],
                (c for c in diagnoser.classes[first] if isinstance(c, Shift)),
                strict=True,
            )
        ]
        if not ways:
            continue
        own = np.concatenate(ways, axis=1)
        length = np.linalg.norm(own, axis=0)
        for second in range(count):
            if second == first or not marks[second]:
                continue
            outside = np.min(
                [
                    np.linalg.norm(own - basis @ (basis.T @ own), axis=0)
                    for basis in map(_orthonormal, marks[second])
                ],
                axis=0,
            )
            shares[first, second] = float(np.median(outside / length))
    return shares


def mark_strengths(diagnoser: PhysicsDiagnoser) -> tuple[FloatArray, ...]:
    """Return how strongly each way a fault can occur marks the survey.

    One array per class, in the order of the diagnoser: the length of the
    whitened mark of every size and direction on the grid of the class, a
    signal-to-noise ratio. Empty for classes without a mark.
    """
    strengths = []
    for components in diagnoser.classes:
        parts = [
            np.linalg.norm(
                whitened(diagnoser, diagnoser.jacobian @ component.basis)
                @ component.coefficients.T,
                axis=0,
            )
            for component in components
            if isinstance(component, Shift)
        ]
        strengths.append(np.concatenate(parts) if parts else np.zeros(0))
    return tuple(strengths)
