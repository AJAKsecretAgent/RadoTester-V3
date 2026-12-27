"""Judge the single-fault readings against every set of limits and summarise.

Reads ``results/readings_single.npy`` (written by ``scripts/run_readings.py
single``) and writes ``results/summary_single.json``, a text report beside
it, and ``results/quiet_sizes.json``, the sizes at which the compound-fault
study puts each fault.
"""

import json
from pathlib import Path
from typing import Any

import numpy as np

from radotester.coverage.matrix import suite_intervals_days
from radotester.diagnose.evaluate import wilson_interval
from radotester.qa.tolerances import load_qa_config
from radotester.studies.config import load_studies_config
from radotester.studies.readings import Reading
from radotester.studies.suite import (
    TESTS,
    Limits,
    end_to_end_mm,
    exposure_days,
    failures,
    scores,
    separations,
)

ROOT = Path(__file__).resolve().parent.parent
CONFIG_DIR = ROOT / "configs"
RESULTS_DIR = ROOT / "results"


def _interval(count: int, total: int, confidence: float) -> list[float]:
    """Return the Wilson score interval of ``count`` in ``total`` as a list."""
    low, high = wilson_interval(count, total, confidence)
    return [round(low, 4), round(high, 4)]


def _first_reaching(probability: np.ndarray, level: float) -> int | None:
    """Return the first step (from 1) at which ``probability`` reaches ``level``."""
    reached = np.flatnonzero(probability >= level)
    return int(reached[0]) + 1 if reached.size else None


def _limit_summary(  # noqa: PLR0913, PLR0917
    table: np.ndarray,
    limits: Limits,
    fault_count: int,
    steps: int,
    intervals: np.ndarray,
    level: float,
    confidence: float,
) -> dict[str, Any]:
    """Return what one set of limits says about every fault and every test."""
    trials = len(table)
    failed = failures(table, limits)
    sound = failed[:, 0]
    by_fault = failed[:, 1:].reshape(trials, fault_count, steps, len(TESTS))
    any_failed = by_fault.any(axis=-1)
    detection = by_fault.mean(axis=0)
    suite = any_failed.mean(axis=0)
    coverage = table[:, :, Reading.COVERAGE]
    loss = (coverage[:, :1] - coverage[:, 1:]).reshape(trials, fault_count, steps)
    plan_loss = 1.0 - coverage[:, 1:].reshape(trials, fault_count, steps)
    exposure = exposure_days(by_fault, intervals)
    faults = []
    for fault in range(fault_count):
        without = [
            _first_reaching(
                np.delete(by_fault[:, fault], test, axis=-1).any(axis=-1).mean(axis=0),
                level,
            )
            for test in range(len(TESTS))
        ]
        passed = ~any_failed[:, fault]
        slipped = []
        for step in range(steps):
            kept = passed[:, step]
            lost = plan_loss[kept, fault, step]
            slipped.append(
                {
                    "passing_trials": int(kept.sum()),
                    "mean_coverage_loss": float(lost.mean()) if kept.any() else None,
                    "max_coverage_loss": float(lost.max()) if kept.any() else None,
                    "mean_coverage_loss_all": float(plan_loss[:, fault, step].mean()),
                }
            )
        noticed = np.isfinite(exposure[:, fault])
        faults.append(
            {
                "detection": np.round(detection[fault], 4).tolist(),
                "suite_detection": np.round(suite[fault], 4).tolist(),
                "first_step_per_test": [
                    _first_reaching(detection[fault, :, test], level)
                    for test in range(len(TESTS))
                ],
                "first_step_suite": _first_reaching(suite[fault], level),
                "first_step_suite_without_test": without,
                "undetected_fraction": np.round(1.0 - suite[fault], 4).tolist(),
                "mean_exposure_days_when_detected": [
                    float(exposure[noticed[:, step], fault, step].mean())
                    if noticed[:, step].any()
                    else None
                    for step in range(steps)
                ],
                "slipped": slipped,
                "mean_extra_coverage_loss": np.round(
                    np.nanmean(loss[:, fault], axis=0), 5
                ).tolist(),
            }
        )
    sound_counts = sound.sum(axis=0)
    return {
        "name": limits.name,
        "false_fail_count": sound_counts.tolist(),
        "false_fail_interval": [
            _interval(int(count), trials, confidence) for count in sound_counts
        ],
        "suite_false_fail_count": int(sound.any(axis=-1).sum()),
        "faults": faults,
    }


def _quiet_sizes(
    summary: dict[str, Any], magnitudes: np.ndarray, levels: tuple[float, ...]
) -> list[list[float]]:
    """Return, per fault, each level times the smallest size the suite detects.

    One size per level, each a fraction of the first step of the fault at
    which the whole suite reaches the detection level; of the largest step
    where it never does.
    """
    sizes = []
    for fault, entry in enumerate(summary["faults"]):
        step = entry["first_step_suite"]
        detected = magnitudes[fault, step - 1 if step is not None else -1]
        sizes.append([float(level * detected) for level in levels])
    return sizes


def _report(summary: dict[str, Any], meta: dict[str, Any], steps: int) -> str:
    """Return the text report of the first set of limits and of the sound machine."""
    lines = [f"Trials: {meta['trials']}, root seed {meta['root_seed']}", ""]
    sound = summary["sound"]
    lines.append(
        "Sound machine, end-to-end offset as read: mean "
        f"{sound['e2e_mean_mm']:.3f} mm, SD {sound['e2e_sd_mm']:.3f} mm, "
        f"95th percentile {sound['e2e_p95_mm']:.3f} mm"
    )
    tests = [test.value for test in TESTS]
    for limit in summary["limit_sets"]:
        lines += [
            "",
            f"=== {limit['name']} ===",
            f"false fails: {limit['false_fail_count']}",
        ]
        lines.append(
            "fault".ljust(26)
            + "".join(name[:10].rjust(11) for name in tests)
            + "      suite"
            + "   unique test"
        )
        for key, unit, top, entry in zip(
            meta["fault_keys"],
            meta["fault_units"],
            summary["max_magnitudes"],
            limit["faults"],
            strict=True,
        ):
            cells = []
            for test, first in enumerate(entry["first_step_per_test"]):
                if first is None:
                    best = max(row[test] for row in entry["detection"])
                    cells.append(f"({best:.2f})".rjust(11))
                else:
                    cells.append(f"{top * first / steps:.2f} {unit}".rjust(11))
            first = entry["first_step_suite"]
            suite = "-" if first is None else f"{top * first / steps:.2f}"
            needed = [
                tests[test][:6]
                for test, other in enumerate(entry["first_step_suite_without_test"])
                if other != first
            ]
            lines.append(
                key.ljust(26)
                + "".join(cells)
                + suite.rjust(11)
                + "   "
                + ",".join(needed)
            )
    return "\n".join(lines) + "\n"


def main() -> None:
    """Analyse the single-fault readings and write the summaries."""
    config = load_studies_config(CONFIG_DIR / "studies.yaml")
    qa = load_qa_config(CONFIG_DIR / "qa_tolerances.yaml")
    table = np.load(RESULTS_DIR / "readings_single.npy")
    meta = json.loads((RESULTS_DIR / "readings_single.json").read_text("utf-8"))
    fault_count = len(meta["fault_keys"])
    steps = config.run.magnitude_steps
    intervals = np.array(suite_intervals_days(qa))
    level = config.analysis.detection_level
    confidence = config.analysis.confidence_level
    magnitudes = np.array([part[0][1] for part in meta["conditions"][1:]]).reshape(
        fault_count, steps
    )
    limit_sets = config.limits()
    film_sigma_mm = config.measurement_chain.film_sigma_mm
    sound_e2e = end_to_end_mm(table[:, 0], film_sigma_mm)
    primary = limit_sets[0]
    areas = separations(scores(table, primary))[1:].reshape(
        fault_count, steps, len(TESTS)
    )
    summary: dict[str, Any] = {
        "trials": len(table),
        "tests": [test.value for test in TESTS],
        "intervals_days": intervals.tolist(),
        "fault_keys": meta["fault_keys"],
        "fault_units": meta["fault_units"],
        "fault_labels": meta["fault_labels"],
        "magnitudes": magnitudes.tolist(),
        "max_magnitudes": magnitudes[:, -1].tolist(),
        "sound": {
            "e2e_mean_mm": float(sound_e2e.mean()),
            "e2e_sd_mm": float(sound_e2e.std()),
            "e2e_p95_mm": float(np.quantile(sound_e2e, 0.95)),
            "e2e_max_mm": float(sound_e2e.max()),
            "coverage": float(table[:, 0, Reading.COVERAGE].mean()),
            "ball_target_mean_mm": float(table[:, 0, Reading.BALL_TARGET_MM].mean()),
            "ball_target_p95_mm": float(
                np.quantile(table[:, 0, Reading.BALL_TARGET_MM], 0.95)
            ),
            "path_max_mean_mm": float(table[:, 0, Reading.PATH_MAX_MM].mean()),
            "alignment_p95_px": float(
                np.quantile(table[:, 0, Reading.ALIGNMENT_PX], 0.95)
            ),
        },
        "separation": np.round(areas, 4).tolist(),
        "limit_sets": [
            _limit_summary(
                table, limits, fault_count, steps, intervals, level, confidence
            )
            for limits in limit_sets
        ],
    }
    (RESULTS_DIR / "summary_single.json").write_text(
        json.dumps(summary, indent=1), encoding="utf-8"
    )
    quiet = _quiet_sizes(
        summary["limit_sets"][0], magnitudes, config.analysis.quiet_levels
    )
    (RESULTS_DIR / "quiet_sizes.json").write_text(
        json.dumps(dict(zip(meta["fault_keys"], quiet, strict=True)), indent=1),
        encoding="utf-8",
    )
    report = _report(summary, meta, steps)
    (RESULTS_DIR / "summary_single.txt").write_text(report, encoding="utf-8")
    print(report)


if __name__ == "__main__":
    main()
