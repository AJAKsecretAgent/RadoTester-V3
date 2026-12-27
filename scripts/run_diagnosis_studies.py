"""Compare three diagnosers of the node survey and write ``results/diagnosis.json``.

The diagnosers are the shipped network, boosted trees on the same numbers,
and the model-based diagnoser of ``radotester.studies.physics``, which sees
no labelled survey. They are scored on the frozen test set of the
classifier, on surveys with more or less measurement noise, on surveys of
machines with two faults, on faults outside the catalogue and on surveys of
fewer nodes. The data sets drawn here are kept in ``results/cache``.
"""

import json
import time
from dataclasses import replace
from itertools import combinations
from pathlib import Path
from typing import Any

import numpy as np
from scipy.special import logsumexp
from sklearn.ensemble import HistGradientBoostingClassifier

from radotester.diagnose.dataset import (
    DataSet,
    DataSource,
    data_source,
    generate_set,
    set_seeds,
)
from radotester.diagnose.evaluate import abstention_threshold, wilson_interval
from radotester.diagnose.model import (
    FitTask,
    ModelKind,
    TrainingData,
    fit_model,
    predict_probabilities,
)
from radotester.diagnose.settings import load_diagnosis_settings
from radotester.errors.faults import (
    MILLIMETRES,
    MILLIRADIANS,
    RAD_PER_MRAD,
    Fault,
    _direction,
    _sign,
    _with_arm,
    _with_imaging,
)
from radotester.errors.sources import ErrorSource
from radotester.errors.state import MachineState
from radotester.kinematics.model import JOINT_COUNT
from radotester.simulation import load_simulator
from radotester.studies.physics import (
    Grids,
    PhysicsDiagnoser,
    log_evidence,
    physics_diagnoser,
)
from radotester.studies.surveys import pair_surveys

ROOT = Path(__file__).resolve().parent.parent
CONFIG_DIR = ROOT / "configs"
RESULTS_DIR = ROOT / "results"
CACHE_DIR = RESULTS_DIR / "cache"

# Children of the root seed of the classifier: 0 to 2 are its training,
# validation and test set; the sets drawn here take the ones after them.
FIRST_EXTRA_CHILD = 3
EXTRA_CHILDREN = 16

GRIDS = Grids(sizes=12, circle=24, sphere=150)
NOISE_DRAWS = 3000
NOISE_FACTORS = (0.5, 1.0, 2.0, 2.6, 4.0)
SWEEP_PER_CLASS = 200
PAIRS_PER_PAIR = 30
UNSEEN_PER_CLASS = 400
NODE_COUNTS = (4, 8, 16, 32)
CONFIDENCE = 0.95
TARGET_ACCURACY = 0.99
BINS = 10
BATCH = 1000

# Pairs of classes that no survey of this kind can tell apart in kind: both
# members move the survey along the same directions (docs/model_card.md).
EQUIVALENT_PAIRS = (
    ("tool_offset", "tool_tilt"),
    ("imager_shift_both", "registration_bias"),
)


def _twist(state: MachineState, mrad: float, rng: np.random.Generator) -> MachineState:
    """Change the twist of one link by ``mrad``; the link, then the sign, drawn."""
    change = np.zeros(JOINT_COUNT)
    change[rng.integers(JOINT_COUNT)] = _sign(rng) * mrad * RAD_PER_MRAD
    return _with_arm(state, link_twist_delta_rad=change)


def _opposed_shift(
    state: MachineState, mm: float, rng: np.random.Generator
) -> MachineState:
    """Shift the two cameras by ``mm`` in opposite directions; the direction drawn."""
    shift_mm = mm * _direction(rng)
    return _with_imaging(state, camera_translation_mm=np.array([shift_mm, -shift_mm]))


def _detector_noise(
    state: MachineState, px: float, _rng: np.random.Generator
) -> MachineState:
    """Add ``px`` of noise on each detector coordinate, in quadrature."""
    noise_px = float(np.hypot(state.imaging.pixel_noise_px, px))
    return replace(state, imaging=replace(state.imaging, pixel_noise_px=noise_px))


UNSEEN_FAULTS = (
    Fault(
        "link_twist",
        "twist of one link",
        MILLIRADIANS,
        2.0,
        ErrorSource.LINK_GEOMETRY,
        _twist,
    ),
    Fault(
        "imager_shift_opposed",
        "opposed shift of the imagers",
        MILLIMETRES,
        3.0,
        ErrorSource.CAMERA_SHIFT,
        _opposed_shift,
    ),
    Fault(
        "detector_noise",
        "detector noise",
        "px",
        3.0,
        ErrorSource.DETECTOR_NOISE,
        _detector_noise,
    ),
)


def _cached(name: str, make: Any) -> dict[str, np.ndarray]:
    """Return the arrays stored under ``name``, making and storing them if absent."""
    path = CACHE_DIR / f"{name}.npz"
    if not path.exists():
        CACHE_DIR.mkdir(parents=True, exist_ok=True)
        np.savez(path, **make())
    with np.load(path) as stored:
        return dict(stored)


def _set_arrays(data: DataSet) -> dict[str, np.ndarray]:
    """Return the arrays of a data set under the names of the cache."""
    return {"X": data.features_mm, "y": data.labels, "fraction": data.fractions}


def _physics_probabilities(
    diagnoser: PhysicsDiagnoser, features: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Return the class probabilities and the log density under the catalogue."""
    evidence = np.concatenate(
        [
            log_evidence(diagnoser, features[start : start + BATCH])
            for start in range(0, len(features), BATCH)
        ]
    )
    total = logsumexp(evidence, axis=1)
    return np.exp(evidence - total[:, None]), total - np.log(evidence.shape[1])


def _groups(keys: list[str]) -> np.ndarray:
    """Return the group of each class: itself, or the first of its equivalent pair."""
    group = np.arange(len(keys))
    for first, second in EQUIVALENT_PAIRS:
        group[keys.index(second)] = keys.index(first)
    return group


def _calibration_error(probabilities: np.ndarray, labels: np.ndarray) -> float:
    """Return the expected calibration error of the largest class probability."""
    confidence = probabilities.max(axis=1)
    correct = probabilities.argmax(axis=1) == labels
    edges = np.linspace(0.0, 1.0, BINS + 1)
    place = np.clip(np.digitize(confidence, edges) - 1, 0, BINS - 1)
    error = 0.0
    for index in range(BINS):
        chosen = place == index
        if chosen.any():
            gap = abs(confidence[chosen].mean() - correct[chosen].mean())
            error += chosen.mean() * gap
    return float(error)


def _proportion(correct: np.ndarray) -> dict[str, Any]:
    """Return a share with its count and Wilson score interval."""
    count, total = int(correct.sum()), len(correct)
    low, high = wilson_interval(count, total, CONFIDENCE)
    return {
        "share": count / total,
        "count": count,
        "total": total,
        "interval": [low, high],
    }


def _score(
    probabilities: np.ndarray, labels: np.ndarray, keys: list[str]
) -> dict[str, Any]:
    """Return the scores of one diagnoser on one labelled set."""
    group = _groups(keys)
    predicted = probabilities.argmax(axis=1)
    top_two = np.argsort(-probabilities, axis=1)[:, :2]
    recall = [float((predicted[labels == k] == k).mean()) for k in range(len(keys))]
    said = [
        float((labels[predicted == k] == k).mean()) if (predicted == k).any() else None
        for k in range(len(keys))
    ]
    return {
        "exact": _proportion(predicted == labels),
        "group": _proportion(group[predicted] == group[labels]),
        "top_two": _proportion((top_two == labels[:, None]).any(axis=1)),
        "calibration_error": _calibration_error(probabilities, labels),
        "recall": dict(zip(keys, recall, strict=True)),
        "precision": dict(zip(keys, said, strict=True)),
    }


def _group_confidence(probabilities: np.ndarray, group: np.ndarray) -> np.ndarray:
    """Return the summed probability of the group of the most probable class."""
    pooled = np.zeros_like(probabilities)
    np.add.at(pooled.T, group, probabilities.T)
    return pooled.max(axis=1)


def _selective(
    validation: np.ndarray,
    validation_labels: np.ndarray,
    test: np.ndarray,
    test_labels: np.ndarray,
    keys: list[str],
) -> dict[str, Any]:
    """Return what abstention does: threshold from validation, scored on test."""
    group = _groups(keys)
    threshold = abstention_threshold(
        _group_confidence(validation, group),
        group[validation.argmax(axis=1)] == group[validation_labels],
        TARGET_ACCURACY,
    )
    answered = _group_confidence(test, group) >= threshold
    right = group[test.argmax(axis=1)] == group[test_labels]
    sound = test_labels == 0
    said_sound = answered & (test.argmax(axis=1) == 0)
    return {
        "threshold": threshold,
        "answered": _proportion(answered),
        "right_among_answered": _proportion(right[answered]),
        "sound_unanswered": _proportion(~answered[sound]),
        "no_fault_right_among_answered": _proportion(sound[said_sound]),
    }


def _area(novel: np.ndarray, known: np.ndarray) -> float:
    """Return the probability that a novel survey scores above a known one."""
    ranks = np.argsort(np.argsort(np.concatenate([novel, known]))) + 1.0
    total = float(ranks[: len(novel)].sum())
    return (total - len(novel) * (len(novel) + 1) / 2) / (len(novel) * len(known))


def main() -> None:  # noqa: PLR0915
    """Draw the sets, fit the models, score them and write the results."""
    simulator = load_simulator(CONFIG_DIR)
    settings = load_diagnosis_settings(CONFIG_DIR)
    source = data_source(simulator, settings)
    run = settings.run
    keys = list(source.class_keys)
    sizes = settings.config.data.full
    seeds = set_seeds(settings.config.seed)
    extra = np.random.SeedSequence(settings.config.seed).spawn(
        FIRST_EXTRA_CHILD + EXTRA_CHILDREN
    )[FIRST_EXTRA_CHILD:]
    started = time.time()

    def drawn(
        name: str, origin: DataSource, seed: Any, per_class: int
    ) -> dict[str, Any]:
        return _cached(
            name, lambda: _set_arrays(generate_set(origin, seed, per_class, run))
        )

    train = drawn("train", source, seeds[0], sizes.train_per_class)
    validation = drawn("validation", source, seeds[1], sizes.validation_per_class)
    test = drawn("test", source, seeds[2], sizes.test_per_class)
    print(f"sets ready after {time.time() - started:.0f} s")

    columns = np.arange(source.layout.size)
    candidate = settings.config.model.candidates[settings.config.model.selected]
    train_set = DataSet(
        train["X"],
        train["y"],
        train["fraction"],
        tuple((i,) for i in range(len(train["y"]))),
    )
    network = fit_model(
        TrainingData(train_set, settings.config.model, len(keys)),
        FitTask(ModelKind.NETWORK, columns, candidate),
    )
    trees = HistGradientBoostingClassifier(
        random_state=settings.config.model.random_state
    ).fit(train["X"], train["y"])
    print(f"models fitted after {time.time() - started:.0f} s")
    physics = physics_diagnoser(
        source, settings.faults, GRIDS, NOISE_DRAWS, np.random.default_rng(extra[0])
    )

    def answers(
        features: np.ndarray, model: PhysicsDiagnoser = physics
    ) -> dict[str, Any]:
        physical, density = _physics_probabilities(model, features)
        return {
            "network": predict_probabilities(network, features),
            "trees": trees.predict_proba(features),
            "physics": physical,
            "physics_density": density,
        }

    names = ("network", "trees", "physics")
    on_test = answers(test["X"])
    on_validation = answers(validation["X"])
    results: dict[str, Any] = {"classes": keys, "test": {}, "selective": {}}
    for name in names:
        results["test"][name] = _score(on_test[name], test["y"], keys)
        results["selective"][name] = _selective(
            on_validation[name], validation["y"], on_test[name], test["y"], keys
        )
        small = (test["fraction"] > 0) & (test["fraction"] < 0.4)  # noqa: PLR2004
        results["test"][name]["exact_small_faults"] = _proportion(
            on_test[name].argmax(axis=1)[small] == test["y"][small]
        )
    pair_scores = {}
    for first, second in (*EQUIVALENT_PAIRS, ("imager_shift_one", "imager_tilt_one")):
        a, b = keys.index(first), keys.index(second)
        chosen = np.isin(test["y"], (a, b))
        pair_scores[f"{first} / {second}"] = {
            name: _proportion(
                np.where(on_test[name][chosen, a] >= on_test[name][chosen, b], a, b)
                == test["y"][chosen]
            )
            for name in names
        }
    results["pairs"] = pair_scores
    print(f"test set scored after {time.time() - started:.0f} s")

    sweep = {}
    for place, factor in enumerate(NOISE_FACTORS):
        noisy = replace(
            source, measurement_noise_mm=factor * source.measurement_noise_mm
        )
        data = drawn(f"noise_{factor}", noisy, extra[1 + place], SWEEP_PER_CLASS)
        matched = physics_diagnoser(
            noisy,
            settings.faults,
            GRIDS,
            NOISE_DRAWS,
            np.random.default_rng(extra[0]),
        )
        scored = answers(data["X"])
        told, _ = _physics_probabilities(matched, data["X"])
        sweep[str(factor)] = {
            "noise_mm": noisy.measurement_noise_mm,
            **{name: _score(scored[name], data["y"], keys) for name in names},
            "physics_told_the_noise": _score(told, data["y"], keys),
        }
    results["noise_sweep"] = sweep
    print(f"noise sweep done after {time.time() - started:.0f} s")

    pairs = list(combinations(range(len(source.faults)), 2))
    compound = _cached(
        "pairs",
        lambda: dict(
            zip(
                ("X", "pair"),
                pair_surveys(source, pairs, PAIRS_PER_PAIR, extra[8], run),
                strict=True,
            )
        ),
    )
    scored = answers(compound["X"])
    truth = compound["pair"] + 1
    group = _groups(keys)
    compound_scores = {}
    for name in names:
        probabilities = scored[name]
        best = probabilities.argmax(axis=1)
        two = np.sort(group[np.argsort(-probabilities, axis=1)[:, :2]], axis=1)
        compound_scores[name] = {
            "flagged_as_faulty": _proportion(best != 0),
            "top_one_is_a_member": _proportion(
                (group[best][:, None] == group[truth]).any(axis=1)
            ),
            "top_two_are_the_pair": _proportion(
                (two == np.sort(group[truth], axis=1)).all(axis=1)
            ),
        }
    results["compound"] = compound_scores
    print(f"compound faults done after {time.time() - started:.0f} s")

    unseen_source = replace(source, faults=UNSEEN_FAULTS)
    unseen = drawn("unseen", unseen_source, extra[9], UNSEEN_PER_CLASS)
    scored = answers(unseen["X"])
    known_faulty = test["y"] > 0
    novelty = {}
    for place, fault in enumerate(UNSEEN_FAULTS, start=1):
        chosen = unseen["y"] == place
        entry: dict[str, Any] = {}
        for name in ("network", "trees"):
            entry[name] = {
                "area": _area(
                    -scored[name][chosen].max(axis=1),
                    -on_test[name][known_faulty].max(axis=1),
                ),
                "called_no_fault": _proportion(
                    scored[name][chosen].argmax(axis=1) == 0
                ),
            }
        entry["physics"] = {
            "area": _area(
                -scored["physics_density"][chosen],
                -on_test["physics_density"][known_faulty],
            ),
            "area_by_largest_probability": _area(
                -scored["physics"][chosen].max(axis=1),
                -on_test["physics"][known_faulty].max(axis=1),
            ),
            "called_no_fault": _proportion(
                scored["physics"][chosen].argmax(axis=1) == 0
            ),
        }
        novelty[fault.key] = entry
    results["unseen"] = novelty
    print(f"unseen faults done after {time.time() - started:.0f} s")

    node_count = len(simulator.room.nodes)
    direction = simulator.room.nodes.direction
    fewer = {}
    for count in NODE_COUNTS:
        chosen_nodes = [0]
        while len(chosen_nodes) < count:
            nearest = np.max(direction @ direction[chosen_nodes].T, axis=1)
            nearest[chosen_nodes] = np.inf
            chosen_nodes.append(int(np.argmin(nearest)))
        kept = source.layout.columns(np.array(sorted(chosen_nodes)), True)
        part = physics.reduced(kept)
        probabilities, _ = _physics_probabilities(part, test["X"][:, kept])
        fewer[str(count)] = _score(probabilities, test["y"], keys)
    fewer[str(node_count)] = results["test"]["physics"]
    results["physics_by_node_count"] = fewer

    (RESULTS_DIR / "diagnosis.json").write_text(
        json.dumps(results, indent=1), encoding="utf-8"
    )
    for name in names:
        entry = results["test"][name]
        print(
            f"{name:8s} exact {entry['exact']['share']:.4f}  group "
            f"{entry['group']['share']:.4f}  top two {entry['top_two']['share']:.4f}  "
            f"ECE {entry['calibration_error']:.4f}"
        )
    print(f"finished after {time.time() - started:.0f} s")


if __name__ == "__main__":
    main()
