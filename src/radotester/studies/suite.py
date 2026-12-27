"""Judging a table of readings: which test fails, how well it separates, how soon.

A table of ``radotester.studies.readings`` holds what every test read in
every trial and condition. Here the readings are set against a set of limits
and summarised: the fraction of trials in which each test fails, the
fraction in which the suite as a whole fails, how well each reading
separates a faulty machine from a sound one whatever the limit, and how long
a fault stays unnoticed.

Lengths in mm, detector coordinates in px, passing rates in per cent,
intervals in days.
"""

from dataclasses import dataclass

import numpy as np
from scipy.stats import rankdata

from radotester.qa.result import QATest
from radotester.studies.readings import (
    E2E_COLUMNS,
    FILM_DRAW_COLUMNS,
    FIRST_GAMMA_COLUMN,
    Reading,
)
from radotester.transforms import BoolArray, FloatArray

TESTS = tuple(QATest)


@dataclass(frozen=True)
class Limits:
    """The limit of every test and what the end-to-end test adds on reading.

    A length fails at or above its limit and the gamma passing rate at or
    below its limit, as in ``radotester.qa.checks``.

    Attributes
    ----------
    name
        What the set is called in tables.
    ball_target_mm, end_to_end_mm, laser_mm, alignment_px
        Limit of the daily check from baseline, of the end-to-end offset, of
        the laser-to-radiation distance and of the pin image.
    path_node_mm, path_rms_mm, path_mean_mm
        Limits of the path verification on the largest miss of a node, on
        the root mean square and on the mean of the misses; ``None`` for a
        limit that the set does not have. The test fails when any fails.
    gamma_column
        Which gamma comparison of the table the delivery QA reads, counted
        from the first.
    gamma_pass_percent
        Passing rate that the delivery QA must exceed.
    film_sigma_mm
        Standard deviation per axis of the film reading error added to the
        end-to-end offset.
    """

    name: str
    ball_target_mm: float
    end_to_end_mm: float
    laser_mm: float
    alignment_px: float
    path_node_mm: float | None
    path_rms_mm: float | None
    path_mean_mm: float | None
    gamma_column: int
    gamma_pass_percent: float
    film_sigma_mm: float


def end_to_end_mm(table: FloatArray, film_sigma_mm: float) -> FloatArray:
    """Return the end-to-end offset as read from the films, mm.

    The offset of the dose, three columns of ``table``, plus the film
    reading error: the film draws of the table times ``film_sigma_mm``. The
    result has the shape of ``table`` without its last axis and is NaN where
    the dose could not be read.
    """
    offset_mm = table[..., list(E2E_COLUMNS)]
    read_mm = offset_mm + film_sigma_mm * table[..., list(FILM_DRAW_COLUMNS)]
    length_mm: FloatArray = np.linalg.norm(read_mm, axis=-1)
    return length_mm


def scores(table: FloatArray, limits: Limits) -> FloatArray:
    """Return one number per test that grows as the test moves toward failing.

    Shape of ``table`` with its last axis replaced by the tests in the order
    of ``QATest``. Each is the reading of the test divided by its limit, so
    that a test fails from one; the path verification takes the largest of
    its ratios, and the delivery QA the share of failing points divided by
    the share allowed. NaN where the test could not be read.
    """
    path = [
        table[..., column] / limit
        for column, limit in (
            (Reading.PATH_MAX_MM, limits.path_node_mm),
            (Reading.PATH_RMS_MM, limits.path_rms_mm),
            (Reading.PATH_MEAN_MM, limits.path_mean_mm),
        )
        if limit is not None
    ]
    full = 100.0
    gamma = table[..., FIRST_GAMMA_COLUMN + limits.gamma_column]
    by_test = {
        QATest.BALL_TARGET: table[..., Reading.BALL_TARGET_MM] / limits.ball_target_mm,
        QATest.END_TO_END: end_to_end_mm(table, limits.film_sigma_mm)
        / limits.end_to_end_mm,
        QATest.LASER_COINCIDENCE: table[..., Reading.LASER_MM] / limits.laser_mm,
        QATest.PATH_VERIFICATION: np.max(path, axis=0),
        QATest.DELIVERY_QA: (full - gamma) / (full - limits.gamma_pass_percent),
        QATest.IMAGER_ALIGNMENT: table[..., Reading.ALIGNMENT_PX] / limits.alignment_px,
    }
    stacked: FloatArray = np.stack([by_test[test] for test in TESTS], axis=-1)
    return stacked


def failures(table: FloatArray, limits: Limits) -> BoolArray:
    """Return whether each test fails or cannot be read, shaped as ``scores``."""
    score = scores(table, limits)
    failed: BoolArray = ~(score < 1.0)
    return failed


def separation(score: FloatArray, sound: FloatArray) -> float:
    """Return the area under the ROC curve of a score against sound machines.

    It is the probability that a faulty machine, drawn at random from
    ``score``, has a higher score than a sound one drawn from ``sound``, ties
    counting one half: 0.5 for a score that tells nothing, 1 for one that
    separates the two without overlap. A score that is NaN counts as higher
    than every number.
    """
    both = np.nan_to_num(np.concatenate([score, sound]), nan=np.inf)
    ranks = rankdata(both)
    faulty_ranks = float(np.sum(ranks[: len(score)]))
    count = len(score) * len(sound)
    return (faulty_ranks - len(score) * (len(score) + 1) / 2) / count


def separations(score: FloatArray) -> FloatArray:
    """Return ``separation`` of every condition and test against condition zero.

    ``score`` has shape (trials, n_conditions, n_tests), as ``scores``
    returns it for a table whose first condition is the sound machine; the
    result has shape (n_conditions, n_tests).
    """
    areas = [
        [
            separation(score[:, condition, test], score[:, 0, test])
            for test in range(score.shape[2])
        ]
        for condition in range(score.shape[1])
    ]
    return np.array(areas)


def exposure_days(failed: BoolArray, interval_days: FloatArray) -> FloatArray:
    """Return how long each occurrence of a fault stays unnoticed, in days.

    ``failed`` has the tests on its last axis and ``interval_days`` holds
    the interval at which each is run. An occurrence is noticed at the next
    run of the most frequent test that fails for it; when the fault appears
    at a time unrelated to the schedule, that is half the interval of that
    test on average. The result has the shape of ``failed`` without its last
    axis and is infinite where no test fails.
    """
    waits = np.where(failed, interval_days / 2.0, np.inf)
    shortest: FloatArray = np.min(waits, axis=-1)
    return shortest
