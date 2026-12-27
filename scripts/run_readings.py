"""Run a readings study and save its table.

Usage: ``python scripts/run_readings.py single`` reads every fault alone at
every step of its range; ``python scripts/run_readings.py compound`` reads
every pair of faults, each at the sizes named in ``results/quiet_sizes.json``
(written by ``scripts/analyse_readings.py``). The tables go to ``results/``.
"""

import argparse
import json
from itertools import combinations
from pathlib import Path

import numpy as np

from radotester.coverage.analysis import load_coverage_study
from radotester.coverage.dosimetry import isodose_threshold
from radotester.simulation import load_simulator
from radotester.studies.config import load_studies_config
from radotester.studies.readings import (
    Condition,
    ReadingsStudy,
    readings_table,
    single_fault_conditions,
)

ROOT = Path(__file__).resolve().parent.parent
CONFIG_DIR = ROOT / "configs"
RESULTS_DIR = ROOT / "results"


def _pair_conditions(quiet: dict[str, list[float]], keys: list[str]) -> list[Condition]:
    """Return the sound machine, each fault alone and each pair, per quiet size."""
    levels = len(next(iter(quiet.values())))
    conditions: list[Condition] = [()]
    for level in range(levels):
        sizes = [quiet[key][level] for key in keys]
        conditions += [((i, sizes[i]),) for i in range(len(keys)) if sizes[i] > 0]
        conditions += [
            ((i, sizes[i]), (j, sizes[j]))
            for i, j in combinations(range(len(keys)), 2)
            if sizes[i] > 0 and sizes[j] > 0
        ]
    return conditions


def main() -> None:
    """Run the study named on the command line and save its table."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study", choices=("single", "compound", "ideal"))
    parser.add_argument("--trials", type=int, default=None)
    arguments = parser.parse_args()

    simulator = load_simulator(CONFIG_DIR)
    coverage = load_coverage_study(simulator, CONFIG_DIR)
    config = load_studies_config(CONFIG_DIR / "studies.yaml")
    keys = [fault.key for fault in coverage.faults]
    planning_sigma_mm = config.measurement_chain.planning_sigma_mm
    if arguments.study == "compound":
        quiet = json.loads((RESULTS_DIR / "quiet_sizes.json").read_text("utf-8"))
        conditions = tuple(_pair_conditions(quiet, keys))
        trials = config.run.compound_trial_count
    else:
        conditions = single_fault_conditions(
            coverage.faults, config.run.magnitude_steps
        )
        trials = config.run.single_trial_count
        if arguments.study == "ideal":
            planning_sigma_mm = 0.0
    trials = arguments.trials or trials
    study = ReadingsStudy(
        program=coverage.program,
        budget=coverage.budget,
        faults=coverage.faults,
        conditions=conditions,
        gammas=config.gammas(coverage.program.config.delivery_qa.gamma),
        planning_sigma_mm=planning_sigma_mm,
        coverage_threshold=isodose_threshold(simulator),
        root_seed=config.run.root_seed,
    )
    table = readings_table(study, trials, config.run.run_settings())
    RESULTS_DIR.mkdir(exist_ok=True)
    np.save(RESULTS_DIR / f"readings_{arguments.study}.npy", table)
    meta = {
        "fault_keys": keys,
        "fault_units": [fault.unit for fault in coverage.faults],
        "fault_labels": [fault.label for fault in coverage.faults],
        "conditions": [[list(part) for part in c] for c in conditions],
        "gamma_criteria": [list(pair) for pair in config.gamma_criteria],
        "planning_sigma_mm": planning_sigma_mm,
        "trials": trials,
        "root_seed": config.run.root_seed,
    }
    (RESULTS_DIR / f"readings_{arguments.study}.json").write_text(
        json.dumps(meta, indent=1), encoding="utf-8"
    )
    print(f"saved {table.shape} to {RESULTS_DIR / f'readings_{arguments.study}.npy'}")


if __name__ == "__main__":
    main()
