"""Judge the compound-fault readings and write ``results/summary_compound.json``.

Reads ``results/readings_compound.npy`` (written by ``scripts/run_readings.py
compound``): the sound machine, then, for each level of
``analysis.quiet_levels``, every fault alone and every pair of faults, each
fault at that fraction of the smallest size the suite detects it alone.
"""

import json
from pathlib import Path
from typing import Any

import numpy as np

from radotester.studies.config import load_studies_config
from radotester.studies.readings import Reading
from radotester.studies.suite import failures

ROOT = Path(__file__).resolve().parent.parent
CONFIG_DIR = ROOT / "configs"
RESULTS_DIR = ROOT / "results"
WORST = 8
DETECTION_LEVEL = 0.95
HALF = 0.5
# A pair counts as found more often than its faults alone from this margin.
MARGIN = 0.1


def _level_summary(
    table: np.ndarray,
    failed: np.ndarray,
    conditions: list[list[list[float]]],
    keys: list[str],
    level: float,
) -> dict[str, Any]:
    """Return what the suite does with the faults alone and in pairs at one level."""
    suite = failed.any(axis=-1)
    coverage = table[:, :, Reading.COVERAGE]
    loss = coverage[:, :1] - coverage
    single = {int(c[0][0]): i for i, c in enumerate(conditions) if len(c) == 1}
    pairs = [(i, c) for i, c in enumerate(conditions) if len(c) > 1]
    alone = np.array([suite[:, single[f]].mean() for f in range(len(keys))])
    rows = []
    for place, condition in pairs:
        first, second = int(condition[0][0]), int(condition[1][0])
        passing = ~suite[:, place]
        rows.append(
            {
                "first": keys[first],
                "second": keys[second],
                "detected": float(suite[:, place].mean()),
                "if_independent": float(
                    1.0 - (1.0 - alone[first]) * (1.0 - alone[second])
                ),
                "either_alone": float(
                    (suite[:, single[first]] | suite[:, single[second]]).mean()
                ),
                "mean_loss": float(loss[:, place].mean()),
                "passing_trials": int(passing.sum()),
                "mean_loss_passing": float(loss[passing, place].mean())
                if passing.any()
                else None,
                "max_loss_passing": float(loss[passing, place].max())
                if passing.any()
                else None,
            }
        )
    detected = np.array([row["detected"] for row in rows])
    either = np.array([row["either_alone"] for row in rows])
    slipped = [r["max_loss_passing"] for r in rows if r["max_loss_passing"] is not None]
    mean_slipped = [
        r["mean_loss_passing"] for r in rows if r["mean_loss_passing"] is not None
    ]
    return {
        "level": level,
        "alone_detected": dict(zip(keys, alone.tolist(), strict=True)),
        "alone_mean": float(alone.mean()),
        "alone_mean_loss": float(
            np.mean([loss[:, single[f]].mean() for f in range(len(keys))])
        ),
        "pair_count": len(rows),
        "pair_detected_mean": float(detected.mean()),
        "pair_detected_min": float(detected.min()),
        "pair_detected_max": float(detected.max()),
        "pairs_reaching_level": int((detected >= DETECTION_LEVEL).sum()),
        "pairs_below_half": int((detected < HALF).sum()),
        "pair_either_alone_mean": float(either.mean()),
        "pairs_more_than_either": int((detected > either + MARGIN).sum()),
        "pair_mean_loss": float(np.mean([row["mean_loss"] for row in rows])),
        "largest_mean_loss_passing": float(max(mean_slipped)) if mean_slipped else None,
        "largest_loss_passing": float(max(slipped)) if slipped else None,
        "least_detected": sorted(rows, key=lambda row: row["detected"])[:WORST],
        "largest_loss": sorted(rows, key=lambda row: -row["mean_loss"])[:WORST],
        "pairs": rows,
    }


def main() -> None:
    """Summarise the compound-fault readings under the first set of limits."""
    table = np.load(RESULTS_DIR / "readings_compound.npy")
    meta = json.loads((RESULTS_DIR / "readings_compound.json").read_text("utf-8"))
    config = load_studies_config(CONFIG_DIR / "studies.yaml")
    limits = config.limits()[0]
    failed = failures(table, limits)
    keys = meta["fault_keys"]
    conditions = meta["conditions"]
    per_level = (len(conditions) - 1) // len(config.analysis.quiet_levels)
    summary: dict[str, Any] = {
        "trials": len(table),
        "limits": limits.name,
        "sound_failing": int(failed[:, 0].any(axis=-1).sum()),
        "levels": [],
    }
    for index, level in enumerate(config.analysis.quiet_levels):
        places = np.arange(1 + index * per_level, 1 + (index + 1) * per_level)
        chosen = np.concatenate([[0], places])
        part = _level_summary(
            table[:, chosen],
            failed[:, chosen],
            [conditions[0], *(conditions[i] for i in places)],
            keys,
            level,
        )
        summary["levels"].append(part)
        print(
            f"level {level}: alone {part['alone_mean']:.3f}, pairs "
            f"{part['pair_detected_mean']:.3f} "
            f"[{part['pair_detected_min']:.2f}, {part['pair_detected_max']:.2f}], "
            f"either alone {part['pair_either_alone_mean']:.3f}, "
            f">=95 %: {part['pairs_reaching_level']} of {part['pair_count']}, "
            f"mean loss {100 * part['pair_mean_loss']:.2f} points"
        )
    (RESULTS_DIR / "summary_compound.json").write_text(
        json.dumps(summary, indent=1), encoding="utf-8"
    )


if __name__ == "__main__":
    main()
