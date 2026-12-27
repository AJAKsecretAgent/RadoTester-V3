"""Tabulate the evidence behind the QA-coverage results.

Reads the stored readings (``results/readings_single.npy``) and the summary
made from them; nothing is simulated again. The tables:

* the largest size, the size grid and the stated source of the range of
  every fault, because "all faults detected" holds only within those ranges.
* which tests detect the faults of the annual test, at the smallest size
  the suite detects and at larger ones, because "caught only by the annual
  test" is true at the former alone.
* what a false fail counts and what no false fail in the trials leaves
  open over a year, because a count per pass of the suite is not a yearly rate.
  Also which of the tightened limits brings each fault forward and which
  causes the false fails, because the daily check is only one of them.
* an interval on every false-fail count, and the test that causes it.
* the two grid sizes around every threshold with the detection share at
  both, and every suite threshold with one test left out.

Writes ``results/coverage_tables.json`` and ``docs/coverage_tables.md``.
"""

import json
from dataclasses import replace
from pathlib import Path
from typing import Any

import numpy as np
from scipy.stats import beta, maxwell

from radotester.coverage.matrix import suite_intervals_days
from radotester.diagnose.evaluate import wilson_interval
from radotester.qa.result import QATest
from radotester.qa.tolerances import load_qa_config
from radotester.studies.config import load_studies_config
from radotester.studies.readings import Reading
from radotester.studies.suite import TESTS, Limits, exposure_days, failures

ROOT = Path(__file__).resolve().parent.parent
CONFIG_DIR = ROOT / "configs"
RESULTS_DIR = ROOT / "results"
DAYS_PER_YEAR = 365.0
PRIMARY = "TG-135.B"
TIGHTER = "Action levels"

# Words of configs/faults.yaml on the ranges. ``_check_quotes`` stops the
# script when one is no longer in that file, so the table cannot drift from it.
GENERAL_QUOTES = (
    "These ranges are this project's choice and are NOT tolerances, "
    "specifications or measured values of any machine.",
    "Each was set so that the fault, alone on an otherwise error-free machine, "
    "fails at least one QA test at the end of its range in most of the ways it "
    "can occur.",
)
# What the file adds for single faults; the others have the general words alone.
OWN_QUOTES = {
    "thermal_expansion": "A rise of 10 K moves the beams of this arm by about "
    "0.24 mm, which no test of the suite fails; the range is widened to 30 K "
    "(about 0.73 mm at the worst node) so that its end is detected by the path "
    "verification.",
    "stale_calibration": "m = 1 is a calibration that corrects nothing.",
    "registration_noise": "only the two-beam check on the ball target fails, in "
    "most runs and not in all (tests/test_faults.py states the measured rates). "
    "The range is not widened to hide this.",
}


def _check_quotes() -> None:
    """Raise ``ValueError`` if a quoted sentence is not in ``faults.yaml``."""
    lines = (CONFIG_DIR / "faults.yaml").read_text("utf-8").splitlines()
    text = " ".join(" ".join(line.strip().lstrip("#") for line in lines).split())
    for quote in (*GENERAL_QUOTES, *OWN_QUOTES.values()):
        if quote not in text:
            raise ValueError(f"not in faults.yaml: {quote}")


def _share(failed: np.ndarray, confidence: float) -> dict[str, Any]:
    """Return count, share and Wilson interval of the trials that fail."""
    count, total = int(failed.sum()), len(failed)
    low, high = wilson_interval(count, total, confidence)
    return {"count": count, "share": count / total, "wilson": [low, high]}


def _threshold(
    failed: np.ndarray, sizes: np.ndarray, level: float, confidence: float
) -> dict[str, Any]:
    """Return the grid sizes around a detection threshold.

    ``failed`` has shape (trials, sizes) and ``sizes`` starts with zero, the
    machine without the fault, so that a first step also has a size below it.
    ``resolved`` says whether both intervals lie clear of ``level``; where
    they do not, more trials could move the threshold by a step.
    """
    reached = np.flatnonzero(failed.mean(axis=0) >= level)
    if not reached.size:
        return {"detected": None, "largest": _share(failed[:, -1], confidence)}
    first = int(reached[0])
    below = _share(failed[:, first - 1], confidence)
    at = _share(failed[:, first], confidence)
    return {
        "detected": float(sizes[first]),
        "not_detected": float(sizes[first - 1]),
        "at_detected": at,
        "at_not_detected": below,
        "resolved": bool(below["wilson"][1] < level <= at["wilson"][0]),
        "stays_detected": bool(reached.size == len(sizes) - first),
    }


def _fault_entry(
    failed: np.ndarray, sizes: np.ndarray, level: float, confidence: float
) -> dict[str, Any]:
    """Return every threshold of one fault; ``failed``: (trials, sizes, tests)."""
    names = [test.value for test in TESTS]
    return {
        "suite": _threshold(failed.any(axis=-1), sizes, level, confidence),
        "tests": {
            name: _threshold(failed[..., i], sizes, level, confidence)
            for i, name in enumerate(names)
        },
        "suite_without": {
            name: _threshold(
                np.delete(failed, i, axis=-1).any(axis=-1), sizes, level, confidence
            )["detected"]
            for i, name in enumerate(names)
        },
    }


def _at_smallest_size(
    entry: dict[str, Any], failed: np.ndarray, sizes: np.ndarray, level: float
) -> dict[str, Any]:
    """Return what each test does at the smallest size the suite detects (6)."""
    size = entry["suite"]["detected"]
    share = failed[:, sizes == size].mean(axis=(0, 1))
    return {
        "size": size,
        "share_failing": {
            test.value: float(value) for test, value in zip(TESTS, share, strict=True)
        },
        "detected_by": [
            test.value
            for test, value in zip(TESTS, share, strict=True)
            if value >= level
        ],
    }


def _false_fails(
    sound: np.ndarray, intervals_days: np.ndarray, confidence: float
) -> dict[str, Any]:
    """Return the false fails of one set of limits.

    ``sound`` has shape (trials, tests): one pass of the suite on each sound
    machine. The yearly numbers multiply a share per run by the runs in a
    year; they take every run as a new draw, which it is not.
    """
    tests = {}
    for i, test in enumerate(TESTS):
        runs = DAYS_PER_YEAR / intervals_days[i]
        entry = _share(sound[:, i], confidence)
        entry["runs_per_year"] = float(runs)
        entry["naive_per_year"] = float(runs * entry["share"])
        entry["naive_per_year_upper"] = float(runs * entry["wilson"][1])
        tests[test.value] = entry
    return {"suite": _share(sound.any(axis=1), confidence), "tests": tests}


def _one_change_at_a_time(
    table: np.ndarray,
    limit_sets: dict[str, Limits],
    summary: dict[str, Any],
    intervals_days: np.ndarray,
    level: float,
) -> dict[str, Any]:
    """Return what each tightened limit does on its own.

    The tighter set changes the daily, the laser and the path limits at once.
    Here each is changed alone in the primary set. ``days_at_primary_size`` is
    the mean time to the first failing test at the size the primary set first
    detects, as in ``scripts/analyse_readings.py``.
    """
    primary, tighter = limit_sets[PRIMARY], limit_sets[TIGHTER]
    variants = {
        PRIMARY: primary,
        "Daily limit alone": replace(primary, ball_target_mm=tighter.ball_target_mm),
        "Laser limit alone": replace(primary, laser_mm=tighter.laser_mm),
        "Path limits alone": replace(
            primary,
            path_node_mm=tighter.path_node_mm,
            path_rms_mm=tighter.path_rms_mm,
        ),
        TIGHTER: tighter,
    }
    magnitudes = np.array(summary["magnitudes"])
    base_step = np.array(
        [fault["first_step_suite"] - 1 for fault in summary["limit_sets"][0]["faults"]]
    )
    rows = np.arange(len(magnitudes))
    base_size = magnitudes[rows, base_step]
    result = {}
    for name, limits in variants.items():
        failed = failures(table, limits)
        by_fault = failed[:, 1:].reshape(len(table), *magnitudes.shape, len(TESTS))
        detected = by_fault.any(axis=-1).mean(axis=0) >= level
        first = magnitudes[rows, detected.argmax(axis=1)]
        size = np.where(detected.any(axis=1), first, np.inf)
        days = exposure_days(by_fault, intervals_days)[:, rows, base_step]
        noticed = np.isfinite(days)
        result[name] = {
            "false_fails": int(failed[:, 0].any(axis=-1).sum()),
            "thresholds": size.tolist(),
            "earlier": [
                summary["fault_keys"][i] for i in rows if size[i] < base_size[i]
            ],
            "days_at_primary_size": [
                float(days[noticed[:, i], i].mean()) for i in rows
            ],
        }
    return result


def _zero_count_bounds(trials: int, confidence: float) -> dict[str, float]:
    """Return the upper bounds on a rate when none of ``trials`` fails (7)."""
    tail = 1.0 - confidence
    return {
        "wilson_two_sided": wilson_interval(0, trials, confidence)[1],
        "clopper_pearson_two_sided": float(beta.ppf(1.0 - tail / 2, 1, trials)),
        "clopper_pearson_one_sided": float(beta.ppf(1.0 - tail, 1, trials)),
    }


def _daily_extrapolation(reading_mm: np.ndarray, limit_mm: float) -> dict[str, float]:
    """Return a yearly false-alarm count of the daily check from a fitted tail (7).

    The reading of a sound machine is the length of a difference of two noisy
    offsets, so a Maxwell distribution (the length of an isotropic normal
    vector) is fitted to it by its mean square. This is an extrapolation past
    every reading seen, and it holds the simulated noise alone.
    """
    scale = float(np.sqrt(np.mean(reading_mm**2) / 3.0))
    per_check = float(maxwell.sf(limit_mm, scale=scale))
    return {
        "limit_mm": limit_mm,
        "largest_reading_mm": float(reading_mm.max()),
        "p95_reading_mm": float(np.quantile(reading_mm, 0.95)),
        "p95_fitted_mm": float(maxwell.ppf(0.95, scale=scale)),
        "fitted_per_check": per_check,
        "fitted_per_year": DAYS_PER_YEAR * per_check,
    }


def _table(header: list[str], rows: list[list[str]]) -> list[str]:
    """Return a Markdown table as lines, with a blank line after it."""
    lines = [header, ["---"] * len(header), *rows]
    return ["| " + " | ".join(line) + " |" for line in lines] + [""]


def _interval_text(share: dict[str, Any]) -> str:
    """Return a share and its interval in per cent."""
    low, high = share["wilson"]
    return f"{share['share']:.1%} ({low:.1%} to {high:.1%})"


def _names(tests: list[str]) -> str:
    """Return test names for a table cell."""
    return ", ".join(tests).replace("_", " ") or "none"


def _threshold_row(label: str, test: str, entry: dict[str, Any]) -> list[str]:
    """Return one row of the bracket table."""
    if entry["detected"] is None:
        largest = _interval_text(entry["largest"])
        return [label, _names([test]), "never", f"at largest size: {largest}", "", ""]
    return [
        label,
        _names([test]),
        f"{entry['not_detected']:g} / {entry['detected']:g}",
        _interval_text(entry["at_not_detected"]),
        _interval_text(entry["at_detected"]),
        "yes" if entry["resolved"] else "no",
    ]


def _markdown(data: dict[str, Any]) -> str:
    """Return the tables as a Markdown document."""
    names = [test.value for test in TESTS]
    faults = data["faults"]
    total, level = data["trials"], data["detection_level"]
    bounds = data["zero_count_upper_bounds"]
    lines = [
        "# Coverage tables",
        "",
        "Written by `scripts/make_coverage_tables.py` from the stored readings; "
        "do not edit by hand.",
        f"{total} simulated machines; a test, or the suite, detects a fault at a "
        f"size when it fails on at least {level:.0%} of them. Limits are "
        f"{PRIMARY} unless stated. Intervals are {data['confidence_level']:.0%} "
        "Wilson score intervals.",
        "",
        "## Fault ranges",
        "",
        "No range has an external source. `configs/faults.yaml` says of all of them:",
        "",
        *[f"> {quote}\n" for quote in GENERAL_QUOTES],
        "The ranges were thus chosen with detection at their end in view, so "
        '"every fault detected within its range" is partly built in. '
        "What the study measures is where in the range detection starts.",
        "",
        *_table(
            ["Fault", "Largest size", "Grid (10 sizes)", "Added by the config"],
            [
                [
                    f["label"],
                    f"{f['sizes'][-1]:g} {f['unit']}",
                    ", ".join(f"{size:g}" for size in f["sizes"]),
                    f'"{f["range_quote"]}"' if f["range_quote"] else "nothing",
                ]
                for f in faults
            ],
        ),
        "## Faults of the annual test",
        "",
        "Faults that only the path verification detects at the smallest size the "
        "suite detects. The shares are of machines on which the daily and the "
        "end-to-end test fail in one pass at that size. The last columns give the "
        "size from which other tests detect the fault.",
        "",
        *_table(
            [
                "Fault",
                "Smallest detected",
                "Daily fails",
                "End-to-end fails",
                "Daily detects from",
                "End-to-end detects from",
                "Any test but path from",
            ],
            [
                [
                    f["label"],
                    f"{f['smallest']['size']:g} {f['unit']}",
                    f"{f['smallest']['share_failing']['ball_target']:.1%}",
                    f"{f['smallest']['share_failing']['end_to_end']:.1%}",
                    *[
                        "never" if size is None else f"{size:g}"
                        for size in (
                            f["thresholds"]["tests"]["ball_target"]["detected"],
                            f["thresholds"]["tests"]["end_to_end"]["detected"],
                            f["thresholds"]["suite_without"]["path_verification"],
                        )
                    ],
                ]
                for f in faults
                if f["smallest"]["detected_by"] == ["path_verification"]
            ],
        ),
        "## What a false fail counts",
        "",
        f"Each of the {total} sound machines goes through the suite once: every "
        "test is run one time. A false fail is a machine that fails at least one "
        "test in that single pass. It is not a rate per day or per year.",
        "",
        f"Upper bounds on a rate after 0 of {total}: Wilson, two-sided "
        f"{bounds['wilson_two_sided']:.2%}; Clopper-Pearson, two-sided "
        f"{bounds['clopper_pearson_two_sided']:.2%}; Clopper-Pearson, one-sided "
        f"{bounds['clopper_pearson_one_sided']:.2%}.",
        "",
        *_table(
            ["Limit set", "False fails", "Share (interval)", "Tests that cause them"],
            [
                [
                    name,
                    f"{entry['suite']['count']} / {total}",
                    _interval_text(entry["suite"]),
                    _names([t for t in names if entry["tests"][t]["count"]]),
                ]
                for name, entry in data["false_fails"].items()
            ],
        ),
        f"### A year of tests, {TIGHTER}",
        "",
        "Naive: the share per run times the runs in a year, every run taken as a "
        "new, independent draw. The laser check and the path verification have no "
        "noise per run in the simulator, so a machine that fails one of them "
        "fails it at every run until it is adjusted.",
        "",
        *_table(
            ["Test", "False fails", "Runs a year", "Naive a year", "Upper bound"],
            [
                [
                    _names([test]),
                    f"{entry['count']} / {total}",
                    f"{entry['runs_per_year']:.0f}",
                    f"{entry['naive_per_year']:.2f}",
                    f"{entry['naive_per_year_upper']:.2f}",
                ]
                for test, entry in data["false_fails"][TIGHTER]["tests"].items()
            ],
        ),
        f"The {total} passes alone therefore leave several false daily alarms per "
        "machine and year open. The size of the readings says more, by "
        "extrapolation: the largest daily reading of a sound machine was "
        f"{data['daily_check']['largest_reading_mm']:.2f} mm against the "
        f"{data['daily_check']['limit_mm']:g} mm limit, and a Maxwell "
        "distribution fitted to the readings gives about "
        f"{data['daily_check']['fitted_per_year']:.2f} false alarms a year. That "
        "number holds the simulated noise alone, not setup error or drift.",
        "",
        f"### Which limit does the work in {TIGHTER}",
        "",
        f"The set tightens three tests at once; here each is tightened alone in the "
        f"{PRIMARY} set. Smaller: faults whose suite threshold falls.",
        "",
        *_table(
            ["Limits", f"False fails / {total}", "Smaller", "Which"],
            [
                [
                    name,
                    str(entry["false_fails"]),
                    str(len(entry["earlier"])),
                    _names(entry["earlier"]),
                ]
                for name, entry in data["one_change_at_a_time"].items()
            ],
        ),
        "Mean days to the first failing test, at the size where the "
        f"{PRIMARY} suite first detects the fault. One pass per machine decides "
        "which tests count as failing, so the chance that a repeated daily or "
        "monthly test fails on a later run is left out.",
        "",
        *_table(
            ["Fault", *data["one_change_at_a_time"]],
            [
                [
                    f["label"],
                    *[
                        f"{entry['days_at_primary_size'][i]:.1f}"
                        for entry in data["one_change_at_a_time"].values()
                    ],
                ]
                for i, f in enumerate(faults)
            ],
        ),
        "## Suite thresholds with one test left out",
        "",
        "Bold where leaving the test out changes the threshold.",
        "",
        *_table(
            ["Fault", "All six", *[f"No {_names([test])}" for test in names]],
            [
                [
                    f["label"],
                    f"{f['thresholds']['suite']['detected']:g} {f['unit']}",
                    *[
                        "**never**"
                        if size is None
                        else f"{size:g}"
                        if size == f["thresholds"]["suite"]["detected"]
                        else f"**{size:g}**"
                        for size in f["thresholds"]["suite_without"].values()
                    ],
                ]
                for f in faults
            ],
        ),
        "## Grid sizes around every threshold",
        "",
        "Sizes: the last not detected / the first detected. Clear: both intervals "
        f"lie clear of {level:.0%}; where they do not, more machines could move "
        "the threshold by a step or more. Size 0 is the sound machine.",
        "",
        *_table(
            ["Fault", "Test", "Sizes", "Share below", "Share at threshold", "Clear"],
            [
                _threshold_row(f"{f['label']} ({f['unit']})", test, entry)
                for f in faults
                for test, entry in (
                    ("suite", f["thresholds"]["suite"]),
                    *f["thresholds"]["tests"].items(),
                )
            ],
        ),
    ]
    return "\n".join(lines).rstrip() + "\n"


def main() -> None:
    """Judge the stored readings and write the tables."""
    _check_quotes()
    config = load_studies_config(CONFIG_DIR / "studies.yaml")
    qa = load_qa_config(CONFIG_DIR / "qa_tolerances.yaml")
    level = config.analysis.detection_level
    confidence = config.analysis.confidence_level
    table = np.load(RESULTS_DIR / "readings_single.npy")
    summary = json.loads((RESULTS_DIR / "summary_single.json").read_text("utf-8"))
    limit_sets = {limits.name: limits for limits in config.limits()}

    # Condition 0 is the sound machine; the faults follow, size by size.
    trials = len(table)
    failed = failures(table, limit_sets[PRIMARY])
    by_fault = failed[:, 1:].reshape(
        trials, len(summary["fault_keys"]), config.run.magnitude_steps, len(TESTS)
    )
    faults = []
    for i, key in enumerate(summary["fault_keys"]):
        sizes = np.array([0.0, *summary["magnitudes"][i]])
        fault_failed = np.concatenate([failed[:, :1], by_fault[:, i]], axis=1)
        entry = _fault_entry(fault_failed, sizes, level, confidence)
        faults.append(
            {
                "key": key,
                "label": summary["fault_labels"][i],
                "unit": summary["fault_units"][i],
                "sizes": summary["magnitudes"][i],
                "range_quote": OWN_QUOTES.get(key),
                "smallest": _at_smallest_size(entry, fault_failed, sizes, level),
                "thresholds": entry,
            }
        )

    intervals_days = np.array(suite_intervals_days(qa))
    data = {
        "trials": trials,
        "passes_of_the_suite_per_machine": 1,
        "detection_level": level,
        "confidence_level": confidence,
        "range_source": list(GENERAL_QUOTES),
        "zero_count_upper_bounds": _zero_count_bounds(trials, confidence),
        "false_fails": {
            name: _false_fails(
                failures(table[:, 0], limits), intervals_days, confidence
            )
            for name, limits in limit_sets.items()
        },
        "one_change_at_a_time": _one_change_at_a_time(
            table,
            limit_sets,
            summary,
            intervals_days,
            level,
        ),
        "daily_check": _daily_extrapolation(
            table[:, 0, Reading.BALL_TARGET_MM], limit_sets[TIGHTER].ball_target_mm
        ),
        "test_order": [test.value for test in QATest],
        "faults": faults,
    }
    (RESULTS_DIR / "coverage_tables.json").write_text(
        json.dumps(data, indent=1), encoding="utf-8"
    )
    (ROOT / "docs" / "coverage_tables.md").write_text(_markdown(data), encoding="utf-8")


if __name__ == "__main__":
    main()
