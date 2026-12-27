"""Settings of the studies: the schema of ``configs/studies.yaml``.

Lengths in mm, the dose criterion of a gamma comparison in per cent.
"""

from pathlib import Path

import numpy as np
from pydantic import NonNegativeFloat, NonNegativeInt, PositiveFloat, PositiveInt

from radotester.configio import ConfigModel, load_config
from radotester.montecarlo.parallel import RunSettings
from radotester.qa.gamma import PERCENT, GammaCriteria
from radotester.qa.tolerances import GammaConfig
from radotester.studies.physics import SurveyDesign
from radotester.studies.suite import Limits


class MeasurementChainConfig(ConfigModel):
    """Standard deviations per axis of the planning and film reading errors, mm."""

    planning_sigma_mm: NonNegativeFloat
    film_sigma_mm: NonNegativeFloat


class StudiesRunConfig(ConfigModel):
    """How many steps and trials the studies run, their seed and their workers."""

    magnitude_steps: PositiveInt
    single_trial_count: PositiveInt
    compound_trial_count: PositiveInt
    root_seed: NonNegativeInt
    worker_count: PositiveInt
    chunk_size: PositiveInt

    def run_settings(self) -> RunSettings:
        """Return the worker count and the chunk size as run settings."""
        return RunSettings(self.worker_count, self.chunk_size)


class LimitSetConfig(ConfigModel):
    """One set of limits: mm, px and per cent; a path limit may be absent."""

    name: str
    ball_target_mm: PositiveFloat
    end_to_end_mm: PositiveFloat
    laser_mm: PositiveFloat
    alignment_px: PositiveFloat
    path_node_mm: PositiveFloat | None
    path_rms_mm: PositiveFloat | None
    path_mean_mm: PositiveFloat | None
    gamma: tuple[PositiveFloat, PositiveFloat]
    gamma_pass_percent: PositiveFloat


class AnalysisConfig(ConfigModel):
    """Levels of the analysis of the readings, all fractions."""

    detection_level: PositiveFloat
    confidence_level: PositiveFloat
    quiet_levels: tuple[PositiveFloat, ...]


class SurveyDesignConfig(ConfigModel):
    """What the extended survey reads beyond the node survey.

    The radiation axis of ``far_node_count`` nodes, spread evenly over the
    plan, is read without image guidance ``far_offset_mm`` beyond the
    target centre; the signed alignment of the imagers is read with it.
    """

    far_node_count: PositiveInt
    far_offset_mm: PositiveFloat

    def design(self, node_count: int) -> SurveyDesign:
        """Return the extended survey of a plan of ``node_count`` nodes."""
        nodes = np.linspace(0, node_count - 1, self.far_node_count).round()
        return SurveyDesign(
            tuple(int(node) for node in nodes), self.far_offset_mm, alignment=True
        )


class StudiesConfig(ConfigModel):
    """Schema of ``configs/studies.yaml``."""

    measurement_chain: MeasurementChainConfig
    survey_design: SurveyDesignConfig
    gamma_criteria: tuple[tuple[PositiveFloat, PositiveFloat], ...]
    run: StudiesRunConfig
    limit_sets: tuple[LimitSetConfig, ...]
    analysis: AnalysisConfig

    def limits(self) -> tuple[Limits, ...]:
        """Return every set of limits, with the film reading error of the chain.

        Raises
        ------
        ValueError
            If a set names a gamma criterion that is not read.
        """
        return tuple(
            Limits(
                name=entry.name,
                ball_target_mm=entry.ball_target_mm,
                end_to_end_mm=entry.end_to_end_mm,
                laser_mm=entry.laser_mm,
                alignment_px=entry.alignment_px,
                path_node_mm=entry.path_node_mm,
                path_rms_mm=entry.path_rms_mm,
                path_mean_mm=entry.path_mean_mm,
                gamma_column=self.gamma_criteria.index(entry.gamma),
                gamma_pass_percent=entry.gamma_pass_percent,
                film_sigma_mm=self.measurement_chain.film_sigma_mm,
            )
            for entry in self.limit_sets
        )

    def gammas(self, base: GammaConfig) -> tuple[GammaCriteria, ...]:
        """Return the criteria of every gamma comparison read.

        The dose criterion (per cent in the file, a fraction here) and the
        distance in mm are those listed; the low-dose threshold and the
        search step in mm are those of ``base``.
        """
        return tuple(
            GammaCriteria(
                dose_fraction=dose_percent / PERCENT,
                distance_mm=distance_mm,
                low_dose_threshold=base.low_dose_threshold,
                search_step_mm=base.search_step_mm,
            )
            for dose_percent, distance_mm in self.gamma_criteria
        )


def load_studies_config(path: Path) -> StudiesConfig:
    """Read and validate the studies file at ``path``."""
    return load_config(path, StudiesConfig)
