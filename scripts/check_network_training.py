"""Check whether the neural network baseline was properly trained.

Refits the shipped network and variants of it on the cached training set of
``run_diagnosis_studies.py`` and scores them on the validation set. The test
set is not read. Writes ``results/network_training.json``.

Usage: python scripts/check_network_training.py
"""

import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any

import numpy as np
from sklearn.neural_network import MLPClassifier
from sklearn.preprocessing import StandardScaler
from threadpoolctl import threadpool_limits

CACHE = Path("results/cache")
OUTPUT = Path("results/network_training.json")
WORKERS = 7
THREADS = 2
SHIPPED: dict[str, Any] = {
    "hidden_layer_sizes": (256, 128),
    "alpha": 1e-2,
    "max_iter": 200,
    "early_stopping": True,
    "validation_fraction": 0.1,
    "n_iter_no_change": 10,
    "random_state": 0,
}
# name: (changes to the shipped settings, share of the training set, mirrored).
# A mirrored training set adds every survey with its sign turned: the errors
# and faults occur with either sign, so the label is the same to first order.
VARIANTS: dict[str, tuple[dict[str, Any], float, bool]] = {
    "shipped": ({}, 1.0, False),
    "seed 1": ({"random_state": 1}, 1.0, False),
    "seed 2": ({"random_state": 2}, 1.0, False),
    "seed 3": ({"random_state": 3}, 1.0, False),
    "eighth of data": ({}, 0.125, False),
    "quarter of data": ({}, 0.25, False),
    "half of data": ({}, 0.5, False),
    "patience 30": ({"n_iter_no_change": 30}, 1.0, False),
    "rate 3e-4": ({"learning_rate_init": 3e-4}, 1.0, False),
    "rate 3e-3": ({"learning_rate_init": 3e-3}, 1.0, False),
    "penalty 0.1": ({"alpha": 0.1}, 1.0, False),
    "penalty 1": ({"alpha": 1.0}, 1.0, False),
    "penalty 3": ({"alpha": 3.0}, 1.0, False),
    "three layers": ({"hidden_layer_sizes": (256, 128, 64)}, 1.0, False),
    "mirrored": ({}, 1.0, True),
    "mirrored, penalty 1": ({"alpha": 1.0}, 1.0, True),
}


def fit(name: str) -> dict[str, Any]:
    """Return the scores and curves of one variant."""
    changes, share, mirrored = VARIANTS[name]
    train = np.load(CACHE / "train.npz")
    held = np.load(CACHE / "validation.npz")
    x, y = train["X"], train["y"]
    picked = np.random.default_rng(0).permutation(len(x))[: int(share * len(x))]
    x, y = x[picked], y[picked]
    if mirrored:
        x, y = np.concatenate([x, -x]), np.concatenate([y, y])
    scaler = StandardScaler().fit(x)
    with threadpool_limits(THREADS):
        network = MLPClassifier(**(SHIPPED | changes)).fit(scaler.transform(x), y)
        inside = float(network.score(scaler.transform(x), y))
        outside = float(network.score(scaler.transform(held["X"]), held["y"]))
    return {
        "name": name,
        "training_surveys": len(x),
        "epochs": int(network.n_iter_),
        "training_accuracy": inside,
        "validation_accuracy": outside,
        "loss": [float(v) for v in network.loss_curve_],
        "held_out_accuracy": [float(v) for v in network.validation_scores_],
        "weights": int(
            sum(w.size for w in network.coefs_)
            + sum(b.size for b in network.intercepts_)
        ),
    }


def main() -> None:
    """Fit every variant and write the scores."""
    with ProcessPoolExecutor(WORKERS) as pool:
        results = list(pool.map(fit, VARIANTS))
    OUTPUT.write_text(json.dumps(results, indent=1), encoding="utf-8")
    for r in results:
        print(
            f"{r['name']:22s} n={r['training_surveys']:6d} epochs={r['epochs']:3d} "
            f"train={100 * r['training_accuracy']:.1f} "
            f"validation={100 * r['validation_accuracy']:.1f} weights={r['weights']}"
        )


if __name__ == "__main__":
    main()
