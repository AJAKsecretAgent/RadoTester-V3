"""Repeat the daily and the monthly check on the same machines, with fresh noise.

The readings study runs the suite once per machine, so its false-alarm
counts carry no time horizon, and its "days hidden" assume that a
test which passes once passes every time. Here
each machine keeps its errors and its fault, and the noise of each run of the
ball-target check (1,000 runs) and of the end-to-end test (60 runs) is drawn
anew. So many runs are needed because a machine that fails rarely shows no
failure in a short record, would count as never failing, and would bias the
wait upwards (by about 10 days for joints 5 and 6 with 100 and 12 runs).
The faults are the nine that only the path verification detects at the
size at which the suite first detects them.

The share of runs that fail gives, per machine, a chance of failing per day
and per month. The mean wait follows by integrating the chance that the fault is
still there, with the fault appearing at a random time between two runs of
each test. The annual test is taken to find it.
What is not repeated: set-up error and drift, which the simulator leaves out.

Usage: python scripts/run_repeated_checks.py  (writes results/repeated_checks.json)
"""

import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from radotester.coverage.analysis import load_coverage_study
from radotester.delivery import tracked_beams
from radotester.dose.e2e import measure_e2e
from radotester.dose.film import film_dose
from radotester.qa.checks import ball_target_check
from radotester.simulation import load_simulator, planned_target_pose
from radotester.studies.config import load_studies_config
from radotester.studies.readings import (
    ReadingsStudy,
    condition_state,
    draw_readings_trial,
)

CONFIGS = Path("configs")
RESULTS = Path("results")
MACHINES = 200
DAYS, MONTHS = 1000, 60
WORKERS = 14
YEAR = 365
REPEAT_STREAM = 20_000
BOOTSTRAPS = 10_000
E2E_LIMIT_MM = 0.95
DAILY_LIMITS_MM = {"TG-135.B": 0.95, "daily action level": 0.5}
# Suite thresholds of the nine faults, from results/coverage_tables.json.
SIZES = {
    "encoder_offset_joint_1": 0.4,
    "encoder_offset_joint_2": 0.6,
    "encoder_offset_joint_3": 0.4,
    "encoder_offset_joint_4": 0.6,
    "encoder_offset_joint_5": 0.6,
    "encoder_offset_joint_6": 0.6,
    "thermal_expansion": 21.0,
    "link_length": 0.6,
    "stale_calibration": 0.2,
}


def read_machines(indices: list[int]) -> tuple[np.ndarray, np.ndarray]:
    """Return the daily and the monthly readings of some machines, in mm.

    Shapes (machines, 1 + faults, DAYS) and (machines, 1 + faults, MONTHS);
    the first condition is the sound machine.
    """
    simulator = load_simulator(CONFIGS)
    coverage = load_coverage_study(simulator, CONFIGS)
    config = load_studies_config(CONFIGS / "studies.yaml")
    chain = config.measurement_chain
    faults = tuple(coverage.faults)
    keys = [fault.key for fault in faults]
    conditions = [(), *(((keys.index(key), size),) for key, size in SIZES.items())]
    study = ReadingsStudy(
        program=coverage.program,
        budget=coverage.budget,
        faults=faults,
        conditions=tuple(conditions),
        gammas=(),
        planning_sigma_mm=chain.planning_sigma_mm,
        coverage_threshold=0.0,
        root_seed=config.run.root_seed,
    )
    dose = simulator.dose
    daily = np.zeros((len(indices), len(conditions), DAYS))
    monthly = np.zeros((len(indices), len(conditions), MONTHS))
    for row, index in enumerate(indices):
        trial = draw_readings_trial(study, index)
        rng = np.random.default_rng([study.root_seed, index, REPEAT_STREAM])
        day_noise = [simulator.draw_noise(rng) for _ in range(DAYS)]
        month_noise = [simulator.draw_noise(rng) for _ in range(MONTHS)]
        film_error = chain.film_sigma_mm * rng.standard_normal((MONTHS, 3))
        for column, condition in enumerate(conditions):
            state = condition_state(study, index, trial, condition)
            daily[row, column] = [
                ball_target_check(
                    study.program, state, noise, trial.baseline_offset_mm
                ).value
                for noise in day_noise
            ]
            for month, noise in enumerate(month_noise):
                beams = tracked_beams(
                    simulator.room, state, planned_target_pose(), noise
                )
                films = tuple(
                    film_dose(dose.beam, beams, simulator.weights, film)
                    for film in dose.films
                )
                measured = measure_e2e(
                    dose.films, simulator.planned_films, films, dose.metric
                )
                offset = measured.offset_mm + film_error[month]
                monthly[row, column, month] = np.linalg.norm(offset)
    return daily, monthly


def still_passing(rates: np.ndarray, runs: np.ndarray) -> np.ndarray:
    """Return the chance that no run of a test has failed yet, per machine.

    ``runs`` is the time in test intervals. The fault appears at a random time
    between two runs, so after n + f intervals either n runs have passed or,
    with chance f, one more.
    """
    whole = np.floor(runs)
    return (1.0 - rates)[:, None] ** whole * (1.0 - (runs - whole) * rates[:, None])


def mean_wait_days(per_day: np.ndarray, per_month: np.ndarray) -> float:
    """Return the mean time a fault stays, from each machine's failing rates."""
    day = np.arange(YEAR + 1.0)
    waiting = (
        (1.0 - day / YEAR)
        * still_passing(per_day, day)
        * still_passing(per_month, day * 12.0 / YEAR)
    )
    return float(np.trapezoid(waiting, day, axis=1).mean())


def machine_interval(per_machine: np.ndarray) -> list[float]:
    """Return the 95 % bootstrap interval of a mean over machines.

    Machines are resampled, not runs: false alarms cluster on a few machines.
    """
    rng = np.random.default_rng(0)
    draws = rng.choice(per_machine, (BOOTSTRAPS, len(per_machine))).mean(axis=1)
    return np.percentile(draws, [2.5, 97.5]).tolist()


def main() -> None:
    """Read every machine and write the rates and the waits."""
    chunks = [list(range(i, min(i + 5, MACHINES))) for i in range(0, MACHINES, 5)]
    with ProcessPoolExecutor(WORKERS) as pool:
        parts = list(pool.map(read_machines, chunks))
    daily = np.concatenate([part[0] for part in parts])
    monthly = np.concatenate([part[1] for part in parts])
    per_month = (monthly >= E2E_LIMIT_MM).mean(axis=2)
    output: dict[str, object] = {"machines": MACHINES, "days": DAYS, "months": MONTHS}
    for name, limit in DAILY_LIMITS_MM.items():
        per_day = (daily >= limit).mean(axis=2)
        output[name] = {
            "daily_limit_mm": limit,
            "false_alarms": int((daily[:, 0] >= limit).sum()),
            "sound_daily_checks": MACHINES * DAYS,
            "false_alarms_per_machine_year": float(YEAR * per_day[:, 0].mean()),
            "false_alarms_per_machine_year_interval": machine_interval(
                YEAR * per_day[:, 0]
            ),
            "sound_machines_with_a_false_alarm": int((per_day[:, 0] > 0).sum()),
            "sound_monthly_fails": int((monthly[:, 0] >= E2E_LIMIT_MM).sum()),
            "sound_monthly_checks": MACHINES * MONTHS,
            "mean_wait_days": {
                key: mean_wait_days(per_day[:, i], per_month[:, i])
                for i, key in enumerate(SIZES, start=1)
            },
            "share_failing_one_daily_check": {
                key: float(per_day[:, i].mean()) for i, key in enumerate(SIZES, start=1)
            },
            "share_failing_one_monthly_check": {
                key: float(per_month[:, i].mean())
                for i, key in enumerate(SIZES, start=1)
            },
        }
    text = json.dumps(output, indent=1)
    (RESULTS / "repeated_checks.json").write_text(text, encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
