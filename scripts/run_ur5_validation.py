"""Test the model-based diagnoser on laser-tracker data of a real UR5 arm.

The data are the UR5 grid poses of Yao et al. (2026),
https://github.com/pauljac7700/serial_robots_datasets (MIT licence): joint
angles commanded and the position a laser tracker then measured.

The kinematic model is calibrated on one part of the poses. Surveys are
drawn from the rest, and a fault is put into each:

- encoder offset ``delta`` of joint i: the pose is labelled with the angle
  ``q_i - delta``. The arm truly stood where an arm with that offset stands
  when it is sent to the label. The survey is then the leftover error of the real
  arm plus the shift the calibrated model gives, so the test asks whether
  real leftover error hides or mimics a fault. It does not test the shift
  itself, which only the accuracy of the calibration supports.
- length error of the upper arm or the forearm: the shift it causes is
  computed with the calibrated model and added to the measured position.

Joint 6 is left out: the point measured lies on its axis and does not move.

Fixed before the first run: 700 poses to calibrate, surveys of 140 poses
from the other 300, sizes uniform from 0.5 to 2 mrad or mm of either sign,
classes equally likely, noise taken from the calibration residuals. The test
is passed if at least 80 % of faults are named exactly and at most 5 % of
healthy surveys are called faulty.

Usage: python scripts/run_ur5_validation.py path/to/3D_UR5_..._grid_cleaned.csv
"""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares
from scipy.spatial.transform import Rotation

from radotester.studies.physics import (
    Component,
    PhysicsDiagnoser,
    Shift,
    evidence_at_unknown_noise,
    log_evidence,
)
from radotester.transforms import FloatArray

# Nominal Denavit-Hartenberg dimensions of the UR5 (standard convention).
LINK_MM = np.array([0.0, -425.0, -392.25, 0.0, 0.0, 0.0])
OFFSET_MM = np.array([89.159, 0.0, 0.0, 109.15, 94.65, 82.3])
TWIST_RAD = np.array([np.pi / 2, 0.0, 0.0, np.pi / 2, -np.pi / 2, 0.0])
TOOL_Z_MM = 31.0

JOINTS = 6
# Parameters: base rotation (3) and shift (3), tool point (3), then encoder
# (mrad), link length (mm), link offset (mm) and twist (mrad) of six joints,
# and the tilt between the parallel axes 2 and 3 (mrad).
ENCODER, LENGTH, OFFSET, TWIST, PARALLEL = 9, 15, 21, 27, 33
PARAMETER_COUNT = 34
NAMES = (
    "no fault",
    "encoder 1",
    "encoder 2",
    "encoder 3",
    "encoder 4",
    "encoder 5",
    "link length",
)
LINK_CLASS = 6
LENGTHS = (LENGTH + 1, LENGTH + 2)

CALIBRATION_COUNT = 700
SURVEY_POSES = 140
SPLITS = 20
SURVEYS_PER_CLASS = 100
SMALLEST, LARGEST = 0.5, 2.0
SIZE_STEPS = 24
NOISE_FACTORS = (0.5, 0.75, 1.0, 1.5, 2.0, 3.0)
POSE_COUNTS = (10, 20, 40, 80, 140)
PASS_EXACT, PASS_FALSE = 0.80, 0.05


def positions_mm(parameters: FloatArray, joints_rad: FloatArray) -> FloatArray:
    """Return where the tool point stands for each row of joint angles, mm."""
    encoder = parameters[ENCODER:LENGTH] / 1e3
    length = LINK_MM + parameters[LENGTH:OFFSET]
    offset = OFFSET_MM + parameters[OFFSET:TWIST]
    twist = TWIST_RAD + parameters[TWIST:PARALLEL] / 1e3
    point = np.tile(
        parameters[6:9] + np.array([0.0, 0.0, TOOL_Z_MM]), (len(joints_rad), 1)
    )
    tilt = Rotation.from_euler("y", parameters[PARALLEL] / 1e3).as_matrix()
    for joint in reversed(range(JOINTS)):
        if joint == 1:
            point = point @ tilt.T
        angle = joints_rad[:, joint] + encoder[joint]
        x, y, z = point.T
        ct, st = np.cos(twist[joint]), np.sin(twist[joint])
        forward, side = x + length[joint], ct * y - st * z
        cos, sin = np.cos(angle), np.sin(angle)
        point = np.stack(
            [
                cos * forward - sin * side,
                sin * forward + cos * side,
                st * y + ct * z + offset[joint],
            ],
            axis=1,
        )
    base = Rotation.from_rotvec(parameters[:3]).as_matrix()
    placed: FloatArray = point @ base.T + parameters[3:6]
    return placed


def calibrated(joints_rad: FloatArray, measured_mm: FloatArray) -> FloatArray:
    """Return the parameters that fit the measured positions best."""

    def residuals(parameters: FloatArray) -> FloatArray:
        miss = (positions_mm(parameters, joints_rad) - measured_mm).ravel()
        # A weak pull to zero settles the directions the data cannot see.
        return np.concatenate([miss, 1e-3 * parameters])

    start = np.zeros(PARAMETER_COUNT)
    fitted: FloatArray = least_squares(residuals, start, x_scale="jac").x
    return fitted


def jacobian(parameters: FloatArray, joints_rad: FloatArray) -> FloatArray:
    """Return the derivative of (measured - expected) by each parameter."""
    step = 1e-2
    columns = []
    for index in range(PARAMETER_COUNT):
        shift = np.zeros(PARAMETER_COUNT)
        shift[index] = step
        columns.append(
            (
                positions_mm(parameters + shift, joints_rad)
                - positions_mm(parameters - shift, joints_rad)
            ).ravel()
            / (2.0 * step)
        )
    return np.array(columns).T


def classes() -> tuple[tuple[Component, ...], ...]:
    """Return what each class of ``NAMES`` does, in the form the diagnoser takes."""
    edges = np.linspace(SMALLEST, LARGEST, SIZE_STEPS + 1)
    sizes = (edges[:-1] + edges[1:]) / 2.0
    signed = np.concatenate([sizes, -sizes])[:, None]
    unit = np.eye(PARAMETER_COUNT)
    encoders: list[tuple[Component, ...]] = [
        (Shift(unit[:, [ENCODER + joint]], signed),) for joint in range(5)
    ]
    link = tuple(Shift(unit[:, [column]], signed) for column in LENGTHS)
    return ((), *encoders, link)


def survey(  # noqa: PLR0913, PLR0917
    label: int,
    size: float,
    column: int,
    fitted: FloatArray,
    joints_rad: FloatArray,
    measured_mm: FloatArray,
) -> FloatArray:
    """Return measured minus expected positions with the fault put in, flat."""
    sent, seen = joints_rad, measured_mm
    if label == LINK_CLASS:
        longer = fitted.copy()
        longer[column] += size
        seen = seen + positions_mm(longer, sent) - positions_mm(fitted, sent)
    elif label:
        sent = sent.copy()
        sent[:, label - 1] -= size / 1e3
    difference: FloatArray = (seen - positions_mm(fitted, sent)).ravel()
    return difference


def split_result(
    joints_rad: FloatArray,
    measured_mm: FloatArray,
    order: FloatArray,
    pose_counts: tuple[int, ...],
    rng: np.random.Generator,
) -> dict[str, list[list[float]]]:
    """Calibrate on the first poses of ``order`` and diagnose surveys of the rest.

    One row per survey: true class, size, class named, and class named when
    the noise is estimated from the survey. Keys give the survey length; the
    ``ideal`` key repeats the main length with the leftover error of the arm
    replaced by independent normal noise of the same covariance.
    """
    train, held = order[:CALIBRATION_COUNT], order[CALIBRATION_COUNT:]
    fitted = calibrated(joints_rad[train], measured_mm[train])
    left = measured_mm[train] - positions_mm(fitted, joints_rad[train])
    block = np.cov(left, rowvar=False)
    noise_mm = float(np.sqrt(np.trace(block) / 3.0))
    root = np.linalg.cholesky(block)
    miss = measured_mm[held] - positions_mm(fitted, joints_rad[held])
    rows: dict[str, list[list[float]]] = {
        "calibration": [[noise_mm, float(np.linalg.norm(miss, axis=1).mean())]]
    }
    whole = jacobian(fitted, joints_rad[held]).reshape(len(held), 3, -1)
    cases = [(str(count), count, False) for count in pose_counts]
    cases.append(("ideal", SURVEY_POSES, True))
    for key, count, ideal in cases:
        rows[key] = []
        for label in range(len(NAMES)):
            for _ in range(SURVEYS_PER_CLASS):
                picked = rng.choice(len(held), count, replace=False)
                size = rng.uniform(SMALLEST, LARGEST) * rng.choice([-1.0, 1.0])
                column = int(rng.choice(LENGTHS))
                poses = joints_rad[held][picked]
                seen = measured_mm[held][picked]
                if ideal:
                    draw = rng.standard_normal((count, 3)) @ root.T
                    seen = positions_mm(fitted, poses) + draw
                features = survey(label, size, column, fitted, poses, seen)[None]
                width = 3 * count
                diagnoser = PhysicsDiagnoser(
                    whole[picked].reshape(width, -1),
                    np.kron(np.eye(count), block),
                    classes(),
                    np.ones(width),
                    np.ones(width),
                    # Below the smallest eigenvalue, so that the covariance
                    # stays positive definite at the smallest noise factor.
                    0.9 * float(np.sqrt(np.linalg.eigvalsh(block)[0])),
                )
                named = int(np.argmax(log_evidence(diagnoser, features)))
                told, _ = evidence_at_unknown_noise(diagnoser, features, NOISE_FACTORS)
                rows[key].append(
                    [label, size if label else 0.0, named, int(np.argmax(told))]
                )
    return rows


def summary(rows: list[list[list[float]]]) -> dict[str, object]:
    """Return the scores of surveys, given one list of rows per split."""
    table = np.array(rows)
    truth, size = table[0, :, 0].astype(int), np.abs(table[:, :, 1])
    result: dict[str, object] = {}
    for name, column in (("fixed_noise", 2), ("estimated_noise", 3)):
        named = table[:, :, column].astype(int)
        right = named == truth
        faulty = truth > 0
        per_split = right[:, faulty].mean(axis=1)
        alarms = (named[:, ~faulty] != 0).mean(axis=1)
        small = faulty[None] & (size < 1.0)
        confusion = [
            [float((named[:, truth == i] == j).mean()) for j in range(len(NAMES))]
            for i in range(len(NAMES))
        ]
        result[name] = {
            "exact": float(per_split.mean()),
            "exact_split_range": [float(per_split.min()), float(per_split.max())],
            "exact_below_one": float(right[small].mean()),
            "missed": float((named[:, faulty] == 0).mean()),
            "false_alarms": float(alarms.mean()),
            "false_alarm_split_range": [float(alarms.min()), float(alarms.max())],
            "confusion": confusion,
            "passed": bool(
                per_split.mean() >= PASS_EXACT and alarms.mean() <= PASS_FALSE
            ),
        }
    return result


def main() -> None:
    """Run the test and write ``results/ur5_validation.json``."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument(
        "--output", type=Path, default=Path("results/ur5_validation.json")
    )
    arguments = parser.parse_args()
    data = np.genfromtxt(
        arguments.data, delimiter=",", names=True, encoding="utf-8-sig"
    )
    joints = np.radians(
        np.stack([data[f"joint_{i}"] for i in range(1, JOINTS + 1)], axis=1)
    )
    measured = np.stack([data[f"{a}_t"] + data[f"{a}_dif"] for a in "xyz"], axis=1)
    count = len(joints)
    seeds = np.random.SeedSequence(0).spawn(SPLITS + 1)
    runs = []
    for seed in seeds[:-1]:
        rng = np.random.default_rng(seed)
        runs.append(
            split_result(joints, measured, rng.permutation(count), POSE_COUNTS, rng)
        )
    output: dict[str, object] = {
        "names": NAMES,
        "calibration_noise_mm": float(np.mean([r["calibration"][0][0] for r in runs])),
        "held_out_error_mm": float(np.mean([r["calibration"][0][1] for r in runs])),
    }
    for key in (*map(str, POSE_COUNTS), "ideal"):
        output[f"random_split_{key}"] = summary([run[key] for run in runs])
    rng = np.random.default_rng(seeds[-1])
    last = split_result(joints, measured, np.arange(count), (SURVEY_POSES,), rng)
    output["last_300_in_order"] = summary([last[str(SURVEY_POSES)]])
    output["last_300_held_out_error_mm"] = last["calibration"][0][1]
    arguments.output.write_text(json.dumps(output, indent=1), encoding="utf-8")
    for key, value in output.items():
        if isinstance(value, dict):
            for noise, scores in value.items():
                shown = {k: v for k, v in scores.items() if k != "confusion"}
                print(key, noise, shown)
        else:
            print(key, value)
    main_scores = output[f"random_split_{SURVEY_POSES}"]
    assert isinstance(main_scores, dict)
    for noise in ("fixed_noise", "estimated_noise"):
        print(noise)
        print(np.round(np.array(main_scores[noise]["confusion"]), 2))


if __name__ == "__main__":
    main()
