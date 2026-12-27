"""Surveys beyond those of the classifier's data sets: two faults at once.

Lengths in mm, angles in rad.
"""

from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np

from radotester.diagnose.dataset import (
    NO_FAULT_CLASS,
    DataSource,
    SampleSpec,
    sample_specs,
)
from radotester.diagnose.survey import node_survey, survey_features
from radotester.errors.faults import apply
from radotester.errors.sources import ErrorSource
from radotester.montecarlo.budget import draw_error_sample, machine_state
from radotester.montecarlo.parallel import RunSettings, map_chunks
from radotester.studies.physics import SurveyDesign, extra_readings
from radotester.transforms import FloatArray


@dataclass(frozen=True, eq=False)
class PairSpec:
    """One survey of a machine with two faults: which faults, and its seed.

    Attributes
    ----------
    first, second
        Place of each fault in the catalogue of the source, from zero.
    seed
        Seed of the machine, of its noise, of the sizes of the two faults
        and of the way each occurs.
    """

    first: int
    second: int
    seed: np.random.SeedSequence


def _pair_rows(source: DataSource, specs: Sequence[PairSpec]) -> FloatArray:
    """Return the feature row of each sample with its two fractions appended, mm."""
    rows = []
    for spec in specs:
        machine_seed, fault_seed = spec.seed.spawn(2)
        machine_rng = np.random.default_rng(machine_seed)
        rng = np.random.default_rng(fault_seed)
        sample = draw_error_sample(machine_rng, source.simulator)
        state = machine_state(sample, source.budget, tuple(ErrorSource))
        fractions = rng.uniform(source.lower_fraction, 1.0, size=2)
        for place, fraction in zip((spec.first, spec.second), fractions, strict=True):
            fault = source.faults[place]
            state = apply(fault, state, float(fraction) * fault.max_magnitude, rng)
        survey = node_survey(
            source.simulator.room,
            state,
            sample.noise,
            source.measurement_noise_mm,
            machine_rng,
        )
        rows.append(np.concatenate([survey_features(survey), fractions]))
    return np.array(rows)


def pair_surveys(
    source: DataSource,
    pairs: Sequence[tuple[int, int]],
    per_pair: int,
    seed: np.random.SeedSequence,
    run: RunSettings,
) -> tuple[FloatArray, FloatArray]:
    """Return surveys of machines with two faults, ``per_pair`` of every pair.

    Each fault of a pair has a size drawn uniformly between the lower
    fraction of ``source`` and one, times its largest magnitude.

    Returns
    -------
    The feature rows, shape (n, n_features) in mm, and the two faults of
    each row as places in the catalogue, shape (n, 2). The rows are the same
    for any ``run``.
    """
    children = seed.spawn(len(pairs) * per_pair)
    specs = [
        PairSpec(*pairs[index % len(pairs)], child)
        for index, child in enumerate(children)
    ]
    table = np.concatenate(map_chunks(_pair_rows, source, specs, run))
    labels = np.array([(spec.first, spec.second) for spec in specs])
    return table[:, :-2], labels


@dataclass(frozen=True, eq=False)
class DesignedSource:
    """A source of surveys that carry the additional numbers of a design."""

    source: DataSource
    design: SurveyDesign


def _designed_rows(origin: DesignedSource, specs: Sequence[SampleSpec]) -> FloatArray:
    """Return the row of each sample: survey, additional numbers, fraction.

    The draws follow ``radotester.diagnose.dataset.sample_survey`` and the
    noise of the additional numbers is drawn after that of the survey, so
    the survey of a sample is the one the classifier's data sets hold.
    """
    source = origin.source
    room = source.simulator.room
    rows = []
    for spec in specs:
        rng = np.random.default_rng(spec.fault_seed)
        drawn = float(rng.uniform(source.lower_fraction, 1.0))
        fraction = drawn if spec.label != NO_FAULT_CLASS else 0.0
        machine_rng = np.random.default_rng(spec.machine_seed)
        sample = draw_error_sample(machine_rng, source.simulator)
        state = machine_state(sample, source.budget, tuple(ErrorSource))
        if spec.label != NO_FAULT_CLASS:
            fault = source.faults[spec.label - 1]
            state = apply(fault, state, fraction * fault.max_magnitude, rng)
        survey = node_survey(
            room, state, sample.noise, source.measurement_noise_mm, machine_rng
        )
        extra = extra_readings(
            room, state, origin.design, source.measurement_noise_mm, machine_rng
        )
        rows.append(np.concatenate([survey_features(survey), extra, [fraction]]))
    return np.array(rows)


def designed_surveys(
    origin: DesignedSource,
    set_seed: np.random.SeedSequence,
    per_class: int,
    run: RunSettings,
) -> tuple[FloatArray, FloatArray, FloatArray]:
    """Return ``per_class`` surveys of every class with their additional numbers.

    The samples are those of ``radotester.diagnose.dataset.generate_set``
    with the same seed.

    Returns
    -------
    The rows, shape (n, n_features + n_extra); the class of each, shape
    (n,); and the fraction of the largest magnitude of its fault, shape (n,).
    """
    specs = sample_specs(set_seed, len(origin.source.class_keys), per_class)
    table = np.concatenate(map_chunks(_designed_rows, origin, specs, run))
    labels = np.array([spec.label for spec in specs])
    return table[:, :-1], labels, table[:, -1]
