"""Tabulate how the diagnosers behave beyond their headline scores.

Writes ``results/diagnosis_details.json`` and ``docs/diagnosis_tables.md``.
Every survey comes from ``results/cache`` and every score from the functions of
``scripts/run_diagnosis_studies.py``, so the numbers compare with the published
ones. The parts:

*   The network on the extended survey. The shipped network is fitted to the
    extended training set with its settings unchanged, and to the standard set
    as a control against the published figure.
*   Accuracy against survey noise. The noise sweep is listed by noise level,
    and the model-based diagnoser is also scored on the 9,000 test surveys with
    the noise estimated from each survey.
*   Two faults at once, for all 136 pairs.
*   The accuracy ceiling. Two faults with identical marks can still differ in
    size, so the best accuracy within a pair is computed from the size ranges,
    without noise and with it, rather than taken as one half.
*   The rank and its tolerance, with the singular values either side of the cut.

Usage: python scripts/run_diagnosis_details.py
"""

import importlib.util
import json
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from pathlib import Path
from typing import Any

import numpy as np
from scipy.special import logsumexp
from sklearn.ensemble import HistGradientBoostingClassifier
from threadpoolctl import threadpool_limits

from radotester.diagnose.dataset import DataSet, data_source
from radotester.diagnose.model import (
    FitTask,
    ModelKind,
    TrainingData,
    fit_model,
    predict_probabilities,
)
from radotester.diagnose.settings import load_diagnosis_settings
from radotester.simulation import load_simulator
from radotester.studies.config import load_studies_config
from radotester.studies.identifiability import RANK_TOLERANCE, whitened
from radotester.studies.physics import (
    ANGLE_BLOCKS,
    BLOCKS,
    PLAIN,
    Grids,
    PhysicsDiagnoser,
    Shift,
    evidence_at_unknown_noise,
    physics_diagnoser,
)

ROOT = Path(__file__).resolve().parent.parent
CONFIG_DIR = ROOT / "configs"
RESULTS_DIR = ROOT / "results"
DOCS_FILE = ROOT / "docs" / "diagnosis_tables.md"

_spec = importlib.util.spec_from_file_location(
    "run_diagnosis_studies", ROOT / "scripts" / "run_diagnosis_studies.py"
)
if _spec is None or _spec.loader is None:
    raise ImportError("scripts/run_diagnosis_studies.py cannot be loaded")
common = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(common)

THREADS = 2
NAMES = {"physics": "Model-based", "network": "Network", "trees": "Trees"}
# Children of the root seed that estimated the survey noise of the published
# standard (run_diagnosis_studies.py) and extended (run_design_study.py) rows.
STANDARD_NOISE_CHILD, EXTENDED_NOISE_CHILD = 3, 40
NOISE_CANDIDATES = (0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0)  # run_noise_study.py
# Surveys drawn from the model-based diagnoser's own densities, and a finer grid
# of sizes and directions: on the shipped one (12, 24, 150) neighbouring points
# of a strong mark lie further apart than the noise, which costs accuracy.
PAIR_DRAWS, CLASS_DRAWS, DRAW_SEED = 10000, 1000, 20261227
FINE_GRIDS = Grids(sizes=40, circle=96, sphere=1500)
FINE_BATCH = 100  # surveys at a time, for memory


def _load(name: str) -> dict[str, np.ndarray]:
    """Return the arrays of one cached set."""
    with np.load(RESULTS_DIR / "cache" / f"{name}.npz") as stored:
        return dict(stored)


def fit_and_predict(kind: str, suffix: str) -> dict[str, np.ndarray]:
    """Fit one learned diagnoser as published; return its class probabilities."""
    settings = load_diagnosis_settings(CONFIG_DIR)
    config = settings.config.model
    train, test = _load(f"train{suffix}"), _load(f"test{suffix}")
    # The standard survey is also what the surveys with two faults hold.
    asked = {"test": test["X"]} | ({} if suffix else {"pairs": _load("pairs")["X"]})
    with threadpool_limits(THREADS):
        if kind == "trees":
            trees = HistGradientBoostingClassifier(random_state=config.random_state)
            trees.fit(train["X"], train["y"])
            return {name: trees.predict_proba(rows) for name, rows in asked.items()}
        rows = tuple((i,) for i in range(len(train["y"])))
        data = DataSet(train["X"], train["y"], train["fraction"], rows)
        network = fit_model(
            TrainingData(data, config, int(train["y"].max()) + 1),
            FitTask(
                ModelKind.NETWORK,
                np.arange(train["X"].shape[1]),
                config.candidates[config.selected],
            ),
        )
        return {name: predict_probabilities(network, x) for name, x in asked.items()}


def estimated_noise(diagnoser: PhysicsDiagnoser, features: np.ndarray) -> np.ndarray:
    """Return the class probabilities with the noise estimated for each survey."""
    evidence, _ = evidence_at_unknown_noise(diagnoser, features, NOISE_CANDIDATES)
    probabilities: np.ndarray = np.exp(
        evidence - logsumexp(evidence, axis=1, keepdims=True)
    )
    return probabilities


def fine_probabilities(diagnoser: PhysicsDiagnoser, rows: np.ndarray) -> np.ndarray:
    """Return the class probabilities on the fine grid, a few surveys at a time."""
    parts = [
        common._physics_probabilities(diagnoser, rows[start : start + FINE_BATCH])[0]
        for start in range(0, len(rows), FINE_BATCH)
    ]
    return np.concatenate(parts)


def model_surveys(
    diagnoser: PhysicsDiagnoser, place: int, count: int, rng: np.random.Generator
) -> np.ndarray:
    """Draw surveys of class ``place`` from the linear model behind the diagnoser.

    Sizes and directions are drawn continuously, not from the grid: two faults
    with identical marks but different grids would otherwise be told apart by
    the grid points themselves.
    """
    spread = np.linalg.cholesky(diagnoser.covariance)
    surveys = rng.standard_normal((count, len(spread))) @ spread.T
    components = diagnoser.classes[place]
    if not components:
        return surveys
    which = rng.integers(len(components), size=count)
    for index, component in enumerate(components):
        rows = np.flatnonzero(which == index)
        if isinstance(component, Shift):
            grid_sizes = np.linalg.norm(component.coefficients, axis=1)
        else:
            grid_sizes = np.sqrt(component.variances)
        # Grid sizes are the middles of cells; half a cell more reaches the edges.
        half = np.ptp(grid_sizes) / (len(np.unique(grid_sizes.round(12))) - 1) / 2
        size = rng.uniform(grid_sizes.min() - half, grid_sizes.max() + half, len(rows))
        if component.basis is None:
            widened = rng.standard_normal((len(rows), len(spread)))
            surveys[rows] += size[:, None] * widened * diagnoser.beam_columns
            continue
        if isinstance(component, Shift) and component.basis.shape[1] == 1:
            picked = component.coefficients[
                rng.integers(len(grid_sizes), size=len(rows))
            ]
            direction = np.sign(picked)  # a sign, where the fault has one
        else:
            direction = rng.standard_normal((len(rows), component.basis.shape[1]))
            if isinstance(component, Shift):
                direction /= np.linalg.norm(direction, axis=1, keepdims=True)
        moved = diagnoser.jacobian @ component.basis
        surveys[rows] += size[:, None] * direction @ moved.T
    return surveys


def noise_free_pair_accuracy(
    diagnoser: PhysicsDiagnoser, first: int, second: int, lower: float
) -> dict[str, Any]:
    """Return the best accuracy within a pair when the size is read without error.

    Both faults take every direction equally often and a size uniform from
    ``lower`` to one times the largest. In the units of the first fault the
    second spans [lower m2, m2]. The best rule names the fault whose density is
    larger at the size seen, which is right half the integral of that density.
    """
    one, other = (diagnoser.classes[place][0] for place in (first, second))
    assert isinstance(one, Shift)
    assert isinstance(other, Shift)
    mark, imitated = (
        whitened(diagnoser, diagnoser.jacobian @ c.basis) for c in (one, other)
    )
    ratio = np.linalg.svd(np.linalg.lstsq(mark, imitated, rcond=None)[0])[1]
    cells = len(np.unique(np.linalg.norm(one.coefficients, axis=1).round(12)))
    top = 1.0 - (1.0 - lower) / cells / 2  # the largest grid size, as a fraction
    m1 = np.linalg.norm(one.coefficients, axis=1).max() / top
    m2 = np.linalg.norm(other.coefficients, axis=1).max() / top * ratio.mean()
    size = np.linspace(0.0, max(m1, m2), 2_000_001)
    densities = [
        ((size >= lower * m) & (size <= m)) / ((1.0 - lower) * m) for m in (m1, m2)
    ]
    return {
        "size_ratio_singular_values": ratio.tolist(),
        "largest_size_first": float(m1),
        "largest_size_second_in_units_of_first": float(m2),
        "accuracy": float(np.trapezoid(np.maximum(*densities), size) / 2.0),
    }


def bound(within: list[float]) -> float:
    """Return the accuracy over 18 equal classes if only the pairs are ever missed."""
    return (14 + 2 * sum(within)) / 18


def rank_report(diagnoser: PhysicsDiagnoser) -> dict[str, Any]:
    """Return the singular values, the cut and whether units move the rank."""
    white = whitened(diagnoser, diagnoser.jacobian)
    values = np.linalg.svd(white, compute_uv=False)
    rank = int(np.sum(values > RANK_TOLERANCE * values[0]))
    # The columns are per rad and per mm; per mrad and per mm the numbers differ,
    # so the cut is shown in those units too, at the same rank.
    per_mrad = np.concatenate(
        [np.full(n, 1e-3 if name in ANGLE_BLOCKS else 1.0) for name, n in BLOCKS]
    )
    scaled = np.linalg.svd(white * per_mrad, compute_uv=False)
    return {
        "matrix": "L^-1 J, with L L^T the survey covariance of a sound machine",
        "shape": list(white.shape),
        "tolerance": f"above {RANK_TOLERANCE:g} times the largest",
        "singular_values": values.tolist(),
        "rank": rank,
        "last_kept": float(values[rank - 1]),
        "first_dropped": float(values[rank]),
        "last_kept_over_largest": float(values[rank - 1] / values[0]),
        "first_dropped_over_largest": float(values[rank] / values[0]),
        "per_mrad_largest": float(scaled[0]),
        "per_mrad_last_kept": float(scaled[rank - 1]),
        "per_mrad_first_dropped": float(scaled[rank]),
        "per_mrad_count_above_tolerance": int(
            np.sum(scaled > RANK_TOLERANCE * scaled[0])
        ),
    }


def pair_hits(
    probabilities: np.ndarray, truth: np.ndarray, group: np.ndarray
) -> dict[str, np.ndarray]:
    """Return, for each survey with two faults, what the diagnoser got right.

    ``merged`` is the published rule: the two faults of an identical-mark pair
    count as one. ``strict`` asks for the exact names.
    """
    best = probabilities.argmax(axis=1)
    two = np.argsort(-probabilities, axis=1)[:, :2]
    hits = {"flagged": best != 0}
    for name, code in (("merged", group), ("strict", np.arange(len(group)))):
        hits[f"member_{name}"] = (code[best][:, None] == code[truth]).any(axis=1)
        hits[f"both_{name}"] = (
            np.sort(code[two], axis=1) == np.sort(code[truth], axis=1)
        ).all(axis=1)
    return hits


def percent(entry: dict[str, Any]) -> str:
    """Return a share with its interval, in percent."""
    low, high = entry["interval"]
    return f"{100 * entry['share']:.1f} [{100 * low:.1f}, {100 * high:.1f}]"


def write_tables(results: dict[str, Any]) -> None:
    """Write the tables of the results as Markdown."""
    lines = [
        "# Diagnosis tables",
        "",
        "Written by `scripts/run_diagnosis_details.py`; do not edit by hand.",
        "Shares are percentages with 95 % Wilson intervals.",
        "",
        "## Learned diagnosers refitted, and noise modes, on the 9,000 test surveys",
        "",
        "| Survey | Diagnoser | Exact | Top two | ECE |",
        "|---|---|---|---|---|",
    ]
    for name, entry in results["test"].items():
        survey, label = name.split(": ")
        lines.append(
            f"| {survey} | {label} | {percent(entry['exact'])} "
            f"| {percent(entry['top_two'])} | {entry['calibration_error']:.3f} |"
        )
    lines += [
        "",
        "## Exact accuracy by survey noise (3,600 separate surveys per level)",
        "",
        "The nominal noise is 0.10 mm.",
        "",
        "| Noise (mm) | Network | Trees | Model-based, fixed at 0.10 mm "
        "| Model-based, estimated |",
        "|---|---|---|---|---|",
    ]
    lines += [
        f"| {row['noise_mm']:.2f} | "
        + " | ".join(
            f"{100 * row[k]:.1f}"
            for k in ("network", "trees", "physics_fixed", "physics_estimated")
        )
        + " |"
        for row in results["noise_sweep"]
    ]
    lines += [
        "",
        "## Accuracy without the two pairs of identical marks",
        "",
        "| Diagnoser | Other 14 classes (7,000 surveys) | Each pair as one class |",
        "|---|---|---|",
    ]
    lines += [
        f"| {NAMES[name]} | {percent(entry['outside_the_pairs'])} "
        f"| {percent(entry['pairs_merged'])} |"
        for name, entry in results["identical_pairs"].items()
    ]
    lines += [
        "",
        "## Two faults at once: all pairs",
        "",
        "`Names one`: the top answer is one of the two faults. `Names both`: the top",
        "two answers are the two faults. `Merged` counts tool offset and tool tilt as",
        "one fault, and likewise shift of both imagers and registration bias, because",
        "their marks are identical; `strict` asks for the exact names.",
        "",
        "| Diagnoser | n | Flagged faulty | Names one, merged | Names both, merged "
        "| Names one, strict | Names both, strict |",
        "|---|---|---|---|---|---|---|",
    ]
    order = ("flagged", "member_merged", "both_merged", "member_strict", "both_strict")
    for name, entry in results["two_faults"]["overall"].items():
        cells = " | ".join(percent(entry[k]) for k in order)
        lines.append(f"| {NAMES[name]} | {entry['flagged']['total']} | {cells} |")
    lines += [
        "",
        "## Two faults at once: pair by pair",
        "",
        "Counts out of n surveys, merged rule, in the order model-based / network /",
        "trees. With n = 30 a count of 15 has an interval of about 33 to 67 %, so",
        "single rows are indicative only.",
        "",
        "| Fault 1 | Fault 2 | n | Flagged faulty | Names one | Names both |",
        "|---|---|---|---|---|---|",
    ]
    for row in results["two_faults"]["by_pair"]:
        cells = " | ".join(
            " / ".join(str(row[name][k]) for name in NAMES)
            for k in ("flagged", "member_merged", "both_merged")
        )
        lines.append(f"| {row['first']} | {row['second']} | {row['n']} | {cells} |")
    DOCS_FILE.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:  # noqa: PLR0915
    """Run the parts in order and write the results."""
    settings = load_diagnosis_settings(CONFIG_DIR)
    simulator = load_simulator(CONFIG_DIR)
    source = data_source(simulator, settings)
    keys = list(source.class_keys)
    group = common._groups(keys)
    design = load_studies_config(CONFIG_DIR / "studies.yaml").survey_design.design(
        len(simulator.room.nodes)
    )
    test, extended = _load("test"), _load("test_extended")
    labels = test["y"]
    results: dict[str, Any] = {"test_surveys_per_class": np.bincount(labels).tolist()}

    # The three fits are independent: one process each, two threads each.
    with ProcessPoolExecutor(3) as pool:
        waiting = {
            "network": pool.submit(fit_and_predict, "network", ""),
            "trees": pool.submit(fit_and_predict, "trees", ""),
            "network_extended": pool.submit(fit_and_predict, "network", "_extended"),
        }
        answers = {name: job.result() for name, job in waiting.items()}
    print("fits done", flush=True)

    seeds = np.random.SeedSequence(settings.config.seed).spawn(EXTENDED_NOISE_CHILD + 1)

    def physics(grids: Grids, child: int, extra: Any) -> PhysicsDiagnoser:
        return physics_diagnoser(
            source,
            settings.faults,
            grids,
            common.NOISE_DRAWS,
            np.random.default_rng(seeds[child]),
            extra,
        )

    standard = physics(common.GRIDS, STANDARD_NOISE_CHILD, PLAIN)
    longer = physics(common.GRIDS, EXTENDED_NOISE_CHILD, design)
    fine = physics(FINE_GRIDS, STANDARD_NOISE_CHILD, PLAIN)
    pairs = _load("pairs")
    answers["physics"] = {
        name: common._physics_probabilities(standard, x)[0]
        for name, x in (("test", test["X"]), ("pairs", pairs["X"]))
    }

    # The network on the extended survey, its control, and the noise modes.
    fixed_extended = common._physics_probabilities(longer, extended["X"])[0]
    scored = {
        "Standard: Model-based, noise fixed at nominal": answers["physics"]["test"],
        "Standard: Model-based, noise estimated": estimated_noise(standard, test["X"]),
        "Standard: Network": answers["network"]["test"],
        "Standard: Trees": answers["trees"]["test"],
        "Extended: Model-based, noise fixed at nominal": fixed_extended,
        "Extended: Model-based, noise estimated": estimated_noise(
            longer, extended["X"]
        ),
        "Extended: Network": answers["network_extended"]["test"],
        "Standard: Model-based, finer grid, tried after the test": fine_probabilities(
            fine, test["X"]
        ),
        "Extended: Model-based, finer grid, tried after the test": fine_probabilities(
            physics(FINE_GRIDS, EXTENDED_NOISE_CHILD, design), extended["X"]
        ),
    }
    results["test"] = {
        name: common._score(probabilities, labels, keys)
        for name, probabilities in scored.items()
    }
    for name, entry in results["test"].items():
        print(
            f"{name:48s} exact {percent(entry['exact'])} top two "
            f"{percent(entry['top_two'])} ECE {entry['calibration_error']:.4f}",
            flush=True,
        )
    published = json.loads((RESULTS_DIR / "diagnosis.json").read_text("utf-8"))
    told = json.loads((RESULTS_DIR / "noise_study.json").read_text("utf-8"))["sweep"]
    results["nominal_noise_mm"] = source.measurement_noise_mm
    results["noise_sweep"] = [
        {
            "noise_mm": entry["noise_mm"],
            "network": entry["network"]["exact"]["share"],
            "trees": entry["trees"]["exact"]["share"],
            "physics_fixed": entry["physics"]["exact"]["share"],
            "physics_estimated": told[factor]["exact"]["share"],
            "median_chosen_noise_mm": told[factor]["median_chosen_factor"]
            * source.measurement_noise_mm,
        }
        for factor, entry in published["noise_sweep"].items()
    ]
    results["published_exact"] = {
        name: published["test"][name]["exact"]["share"] for name in NAMES
    }

    # What the identical pairs cost, and the best that is possible.
    places = [tuple(keys.index(k) for k in pair) for pair in common.EQUIVALENT_PAIRS]
    outside = ~np.isin(labels, np.ravel(places))
    results["identical_pairs"] = {}
    for name in NAMES:
        predicted = answers[name]["test"].argmax(axis=1)
        results["identical_pairs"][name] = {
            "outside_the_pairs": common._proportion((predicted == labels)[outside]),
            "pairs_merged": common._proportion(group[predicted] == group[labels]),
        }
    rng = np.random.default_rng(DRAW_SEED)
    ceiling: dict[str, Any] = {"guessing": bound([0.5, 0.5]), "pairs": {}}
    for pair in places:
        drawn = np.concatenate([model_surveys(fine, k, PAIR_DRAWS, rng) for k in pair])
        truth = np.repeat([0, 1], PAIR_DRAWS)
        entry = {
            "noise_free": noise_free_pair_accuracy(fine, *pair, source.lower_fraction)
        }
        for name, diagnoser in (("shipped_grid", standard), ("fine_grid", fine)):
            two = replace(diagnoser, classes=tuple(diagnoser.classes[k] for k in pair))
            posterior = fine_probabilities(two, drawn)
            entry[name] = common._proportion(posterior.argmax(axis=1) == truth)
        ceiling["pairs"][" / ".join(keys[k] for k in pair)] = entry
    ceiling["size_read_without_error"] = bound(
        [entry["noise_free"]["accuracy"] for entry in ceiling["pairs"].values()]
    )
    ceiling["size_read_with_survey_noise"] = bound(
        [entry["fine_grid"]["share"] for entry in ceiling["pairs"].values()]
    )
    # The same with nothing assumed perfect: all 18 classes, linear model exact.
    drawn = np.concatenate(
        [model_surveys(fine, k, CLASS_DRAWS, rng) for k in range(len(keys))]
    )
    ceiling["all_classes_under_the_linear_model"] = common._score(
        fine_probabilities(fine, drawn),
        np.repeat(np.arange(len(keys)), CLASS_DRAWS),
        keys,
    )
    results["ceiling"] = ceiling

    # Two faults at once, overall and pair by pair.
    truth = pairs["pair"] + 1
    hits = {name: pair_hits(answers[name]["pairs"], truth, group) for name in NAMES}
    results["two_faults"] = {
        "overall": {
            name: {k: common._proportion(v) for k, v in hit.items()}
            for name, hit in hits.items()
        },
        "by_pair": [],
    }
    for first, second in np.unique(truth, axis=0):
        rows = (truth == (first, second)).all(axis=1)
        results["two_faults"]["by_pair"].append(
            {"first": keys[first], "second": keys[second], "n": int(rows.sum())}
            | {
                name: {k: int(v[rows].sum()) for k, v in hit.items()}
                for name, hit in hits.items()
            }
        )

    # The rank, its tolerance and the gap in the singular values.
    results["rank"] = {
        "standard": rank_report(standard),
        "extended": rank_report(longer),
    }

    (RESULTS_DIR / "diagnosis_details.json").write_text(
        json.dumps(results, indent=1), encoding="utf-8"
    )
    write_tables(results)
    print("written", flush=True)


if __name__ == "__main__":
    main()
