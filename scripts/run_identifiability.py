"""Report what a node survey can tell apart and write ``results/identifiability.json``.

Three things, all from the linear model of the survey and none from
simulated faults: how many directions of the parameter space the survey
sees, how strongly every fault of the catalogue marks it, and how small the
angle between the marks of every two faults is.
"""

import json
from pathlib import Path
from typing import Any

import numpy as np

from radotester.diagnose.dataset import DataSource, data_source
from radotester.diagnose.settings import load_diagnosis_settings
from radotester.errors.faults import FaultsConfig
from radotester.simulation import load_simulator
from radotester.studies.config import load_studies_config
from radotester.studies.identifiability import (
    mark_strengths,
    observability,
    principal_angles_rad,
    unmatched_shares,
)
from radotester.studies.physics import PLAIN, Grids, SurveyDesign, physics_diagnoser

ROOT = Path(__file__).resolve().parent.parent
CONFIG_DIR = ROOT / "configs"
RESULTS_DIR = ROOT / "results"

GRIDS = Grids(sizes=12, circle=24, sphere=150)
NOISE_DRAWS = 3000
SEED = 20261226
CLOSEST = 12


def _report(
    source: DataSource, faults: FaultsConfig, design: SurveyDesign
) -> dict[str, Any]:
    """Return the report of the survey that ``design`` extends, and print it."""
    diagnoser = physics_diagnoser(
        source, faults, GRIDS, NOISE_DRAWS, np.random.default_rng(SEED), design
    )
    keys = list(source.class_keys)
    seen = observability(diagnoser)
    smallest, largest = principal_angles_rad(diagnoser)
    angles, widest = np.degrees(smallest), np.degrees(largest)
    strengths = mark_strengths(diagnoser)
    pairs = sorted(
        (
            (
                float(angles[first, second]),
                float(widest[first, second]),
                keys[first],
                keys[second],
            )
            for first in range(len(keys))
            for second in range(first + 1, len(keys))
            if np.isfinite(angles[first, second])
        ),
    )
    report: dict[str, Any] = {
        "rank": seen.rank,
        "parameter_count": seen.parameter_count,
        "feature_count": int(diagnoser.jacobian.shape[0]),
        "singular_values": seen.singular_values.tolist(),
        "block_ranks": seen.block_ranks,
        "class_keys": keys,
        "smallest_angle_deg": [
            [None if np.isnan(value) else float(value) for value in row]
            for row in angles
        ],
        "largest_angle_deg": [
            [None if np.isnan(value) else float(value) for value in row]
            for row in widest
        ],
        "mark_strength": {
            key: {
                "smallest": float(strength.min()),
                "median": float(np.median(strength)),
                "largest": float(strength.max()),
            }
            for key, strength in zip(keys, strengths, strict=True)
            if strength.size
        },
        "unmatched_share": [
            [None if np.isnan(value) else float(value) for value in row]
            for row in unmatched_shares(diagnoser)
        ],
        "closest_pairs_deg": [
            {"smallest": angle, "largest": wide, "first": first, "second": second}
            for angle, wide, first, second in pairs[:CLOSEST]
        ],
    }
    print(f"rank {seen.rank} of {seen.parameter_count}; blocks {seen.block_ranks}")
    for key, strength in report["mark_strength"].items():
        print(f"{key:24s} {strength['smallest']:8.1f} {strength['median']:8.1f}")
    for angle, wide, first, second in pairs[:CLOSEST]:
        print(f"{angle:6.1f} to {wide:5.1f} deg  {first} | {second}")

    return report


def main() -> None:
    """Report on the node survey and on the extended survey."""
    simulator = load_simulator(CONFIG_DIR)
    settings = load_diagnosis_settings(CONFIG_DIR)
    studies = load_studies_config(CONFIG_DIR / "studies.yaml")
    source = data_source(simulator, settings)
    extended = studies.survey_design.design(len(simulator.room.nodes))
    RESULTS_DIR.mkdir(exist_ok=True)
    for name, design in (
        ("identifiability", PLAIN),
        ("identifiability_extended", extended),
    ):
        report = _report(source, settings.faults, design)
        (RESULTS_DIR / f"{name}.json").write_text(
            json.dumps(report, indent=1), encoding="utf-8"
        )


if __name__ == "__main__":
    main()
