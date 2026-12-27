"""Find where the UR5 test of the diagnoser stops working.

Two harder checks than ``run_ur5_validation.py``, chosen after its result was
seen and therefore exploratory: faults below 0.5 mrad or mm, and a base frame
that is placed anew between calibration and survey, so that its position
(5 mm) and direction (10 mrad) are unknown. Each is scored with the leftover
error of the real arm and with ideal independent noise of the same covariance.
Writes ``results/ur5_limits.json``.

Usage: python scripts/run_ur5_limits.py path/to/3D_UR5_..._grid_cleaned.csv
"""

import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any

import numpy as np
import run_ur5_validation as base
from threadpoolctl import threadpool_limits

from radotester.studies.physics import PhysicsDiagnoser, log_evidence

RANGES = ((0.05, 0.1), (0.1, 0.2), (0.2, 0.5), (0.5, 2.0))
RANDOM_SPLITS = 10
WORKERS = 6
POSE_DRAWS = 60
SURVEYS_PER_DRAW = 1
FRAME_VARIANCE = np.array([1e-4] * 3 + [25.0] * 3)
OUTPUT = Path("results/ur5_limits.json")


def split(task: tuple[str, int]) -> list[dict[str, Any]]:
    """Return the scored surveys of one split; the last is in measured order."""
    path, index = task
    data = np.genfromtxt(path, delimiter=",", names=True, encoding="utf-8-sig")
    joints = np.radians(np.stack([data[f"joint_{i}"] for i in range(1, 7)], axis=1))
    measured = np.stack([data[f"{a}_t"] + data[f"{a}_dif"] for a in "xyz"], axis=1)
    rng = np.random.default_rng([7, index])
    ordered = index == RANDOM_SPLITS
    order = np.arange(len(joints)) if ordered else rng.permutation(len(joints))
    train, held = order[: base.CALIBRATION_COUNT], order[base.CALIBRATION_COUNT :]
    fitted = base.calibrated(joints[train], measured[train])
    left = measured[train] - base.positions_mm(fitted, joints[train])
    block = np.cov(left, rowvar=False)
    root = np.linalg.cholesky(block)
    whole = base.jacobian(fitted, joints[held]).reshape(len(held), 3, -1)
    count = base.SURVEY_POSES
    results = []
    for low, high in RANGES:
        base.SMALLEST, base.LARGEST = low, high
        classes = base.classes()
        for moved in (False, True):
            for real in (True, False):
                rows: list[list[int]] = []
                for _ in range(POSE_DRAWS):
                    picked = rng.choice(len(held), count, replace=False)
                    jacobian = whole[picked].reshape(3 * count, -1)
                    poses = joints[held][picked]
                    noise = rng.standard_normal((count, 3)) @ root.T
                    ideal = base.positions_mm(fitted, poses) + noise
                    seen = measured[held][picked] if real else ideal
                    labels = np.repeat(range(len(base.NAMES)), SURVEYS_PER_DRAW)
                    surveys = [
                        base.survey(
                            int(label),
                            rng.uniform(low, high) * rng.choice([-1, 1]),
                            int(rng.choice(base.LENGTHS)),
                            fitted,
                            poses,
                            seen,
                        )
                        for label in labels
                    ]
                    covariance = np.kron(np.eye(count), block)
                    if moved:
                        frame = jacobian[:, : len(FRAME_VARIANCE)]
                        covariance += (frame * FRAME_VARIANCE) @ frame.T
                    ones = np.ones(3 * count)
                    diagnoser = PhysicsDiagnoser(
                        jacobian, covariance, classes, ones, ones, 0.0
                    )
                    with threadpool_limits(2):
                        named = log_evidence(diagnoser, np.array(surveys)).argmax(1)
                    rows += np.stack([labels, named], axis=1).tolist()
                results.append(
                    {
                        "split": "measured order" if ordered else "random",
                        "range": [low, high],
                        "frame_moved": moved,
                        "real_error": real,
                        "rows": rows,
                    }
                )
    return results


def main() -> None:
    """Run every split and write the scores."""
    tasks = [(sys.argv[1], index) for index in range(RANDOM_SPLITS + 1)]
    with ProcessPoolExecutor(WORKERS) as pool:
        parts = [part for result in pool.map(split, tasks) for part in result]
    pooled: dict[str, dict[str, Any]] = {}
    for part in parts:
        rows = part.pop("rows")
        key = json.dumps(part)
        pooled.setdefault(key, {**part, "rows": []})["rows"] += rows
    scores = []
    for part in pooled.values():
        rows = np.array(part.pop("rows"))
        faulty = rows[:, 0] > 0
        right = rows[:, 0] == rows[:, 1]
        part["exact"] = float(right[faulty].mean())
        part["false_alarms"] = float(1.0 - right[~faulty].mean())
        part["recall"] = {
            name: float(right[rows[:, 0] == index].mean())
            for index, name in enumerate(base.NAMES)
        }
        scores.append(part)
        print({k: v for k, v in part.items() if k != "recall"})
    OUTPUT.write_text(json.dumps(scores, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
