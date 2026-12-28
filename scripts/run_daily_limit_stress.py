"""Sweep the limit of the daily check, with set-up error and drift added.

``run_repeated_checks.py`` compares two daily limits on a machine without
set-up error or drift. This script asks whether the 0.5 mm limit still holds
up with both, and how the limits around it compare.

The offset the daily check reads is, to within 0.005 mm, a fixed vector of the
machine and its fault plus Gaussian noise that is the same for every machine.
The simulator gives the fixed vectors (noise-free runs) and the covariance of
the noise; the chance that the reading exceeds a limit is then integrated over
the noise rather than counted, so rare false alarms are resolved too. The
end-to-end test is treated in the same way.

Added to the machine of the readings study:

* Set-up and reading error: a normal error per axis, new at every daily check
  and also in the one run that sets the baseline. With 0.1 mm the day-to-day
  standard deviation is 0.12 to 0.13 mm per axis; daily film checks measured
  0.06 to 0.14 mm (Garcia-Fuentes et al. 2023, Table 1,
  doi:10.1002/acm2.14053). 0.2 mm is a pessimistic case.
* Drift: the beam moves away from the baseline in a straight line at a constant
  rate, normal per axis, with the given standard deviation after one year.
  No published value was found, so both sizes are assumptions of this project.
  The baseline is set anew at the annual test.

A false alarm is a failed daily check of a sound machine. A fault appears at a
random time of the year and stays until a daily or an end-to-end test fails or
the annual test finds it.

Usage: python scripts/run_daily_limit_stress.py  (about 3 minutes)
Writes results/daily_limit_stress.json.
"""

import json
from concurrent.futures import ProcessPoolExecutor
from itertools import repeat
from pathlib import Path
from typing import Any

import numpy as np
from run_repeated_checks import E2E_LIMIT_MM, SIZES, YEAR, machine_interval
from scipy.stats import norm, qmc

from radotester.coverage.analysis import load_coverage_study
from radotester.delivery import tracked_beams
from radotester.dose.e2e import measure_e2e
from radotester.dose.film import film_dose
from radotester.errors.imaging import LocalizationNoise
from radotester.qa.checks import ball_target_offset_mm
from radotester.simulation import load_simulator, planned_target_pose
from radotester.studies.config import load_studies_config
from radotester.studies.readings import (
    ReadingsStudy,
    condition_state,
    draw_readings_trial,
)

CONFIGS = Path("configs")
OUTPUT = Path("results/daily_limit_stress.json")
WORKERS = 12
MACHINES = 1000
CHUNK = 20
# Noise draws per machine for the covariances; they are pooled over machines.
DAILY_DRAWS, E2E_DRAWS = 40, 2
LIMITS_MM = np.round(np.arange(0.30, 0.951, 0.05), 2)
# Name: set-up error (mm per axis), drift (mm per axis after a year).
SCENARIOS = {
    "none": (0.0, 0.0),
    "set-up 0.1": (0.1, 0.0),
    "drift 0.1": (0.0, 0.1),
    "set-up 0.1, drift 0.1": (0.1, 0.1),
    "set-up 0.2, drift 0.2": (0.2, 0.2),
}
# Baseline runs averaged: one, as in the readings study, or ten.
BASELINE_RUNS = (1, 10)
STRESS_STREAM = 30_000
NOISE_POINTS = 4096
# Days at which the failing chance is computed; in between it is interpolated.
KNOTS = np.linspace(0.0, YEAR, 9)
MONTH_DAYS = YEAR / 12
PHASES = 10


def read_machines(indices: list[int]) -> dict[str, np.ndarray]:
    """Return noise-free offsets and noise draws of some machines, in mm.

    ``daily`` and ``e2e`` have shape (machines, 1 + faults, 3), the sound
    machine first. The daily offsets are measured from the sound machine;
    ``baseline`` is the noise of the run that set the baseline.
    """
    simulator = load_simulator(CONFIGS)
    coverage = load_coverage_study(simulator, CONFIGS)
    config = load_studies_config(CONFIGS / "studies.yaml")
    faults = tuple(coverage.faults)
    keys = [fault.key for fault in faults]
    conditions = [(), *(((keys.index(key), size),) for key, size in SIZES.items())]
    study = ReadingsStudy(
        program=coverage.program,
        budget=coverage.budget,
        faults=faults,
        conditions=tuple(conditions),
        gammas=(),
        planning_sigma_mm=config.measurement_chain.planning_sigma_mm,
        coverage_threshold=0.0,
        root_seed=config.run.root_seed,
    )
    dose = simulator.dose

    def e2e_offset(state: Any, noise: LocalizationNoise) -> np.ndarray:
        beams = tracked_beams(simulator.room, state, planned_target_pose(), noise)
        films = tuple(
            film_dose(dose.beam, beams, simulator.weights, film) for film in dose.films
        )
        planned = simulator.planned_films
        return measure_e2e(dose.films, planned, films, dose.metric).offset_mm

    parts: dict[str, list[Any]] = {
        name: []
        for name in ("daily", "baseline", "e2e", "daily_noise", "e2e_noise", "setup")
    }
    parts["drift"] = []
    for index in indices:
        trial = draw_readings_trial(study, index)
        rng = np.random.default_rng([study.root_seed, index, STRESS_STREAM])
        noise = [simulator.draw_noise(rng) for _ in range(DAILY_DRAWS)]
        silent = LocalizationNoise(
            np.zeros_like(noise[0].detector),
            np.zeros_like(noise[0].position),
            np.zeros_like(noise[0].rotation),
        )
        states = [condition_state(study, index, trial, c) for c in conditions]
        fixed = np.array(
            [ball_target_offset_mm(study.program, state, silent) for state in states]
        )
        delivered = np.array([e2e_offset(state, silent) for state in states])
        parts["daily"].append(fixed - fixed[0])
        parts["baseline"].append(trial.baseline_offset_mm - fixed[0])
        parts["e2e"].append(delivered)
        parts["daily_noise"].append(
            [
                ball_target_offset_mm(study.program, states[0], n) - fixed[0]
                for n in noise
            ]
        )
        parts["e2e_noise"].append(
            [e2e_offset(states[0], n) - delivered[0] for n in noise[:E2E_DRAWS]]
        )
        # Unit draws, shared by all scenarios so that they differ only in size.
        parts["setup"].append(rng.standard_normal(3))
        parts["drift"].append(rng.standard_normal(3))
    return {name: np.array(values) for name, values in parts.items()}


def exceedance(
    means: np.ndarray, covariance: np.ndarray, limits: np.ndarray
) -> np.ndarray:
    """Return the chance that |mean + noise| reaches each limit.

    ``means`` has shape (..., 3); the limits are the last axis of the result.
    The normal noise is integrated over a fixed set of quasi-random points.
    """
    uniform = qmc.Sobol(3, seed=0).random(NOISE_POINTS)
    points = norm.ppf(uniform) @ np.linalg.cholesky(covariance).T
    flat = means.reshape(-1, 3)
    out = np.empty((len(flat), len(limits)))
    for start in range(0, len(flat), 1000):
        part = flat[start : start + 1000]
        square = (
            (part**2).sum(axis=1)[:, None]
            + 2.0 * part @ points.T
            + (points**2).sum(axis=1)
        )
        for column, limit in enumerate(limits):
            out[start : start + 1000, column] = (square >= limit**2).mean(axis=1)
    return out.reshape(*means.shape[:-1], len(limits))


def by_day(at_knots: np.ndarray) -> np.ndarray:
    """Interpolate chances known at ``KNOTS`` (first axis) to the days 1 to 365."""
    days = np.arange(1, YEAR + 1)
    place = np.clip(np.searchsorted(KNOTS, days) - 1, 0, len(KNOTS) - 2)
    share = (days - KNOTS[place]) / (KNOTS[place + 1] - KNOTS[place])
    share = share.reshape(-1, *([1] * (at_knots.ndim - 1)))
    return (1.0 - share) * at_knots[place] + share * at_knots[place + 1]


def mean_wait_days(daily: np.ndarray, monthly: np.ndarray) -> np.ndarray:
    """Return the mean days a fault stays, averaged over when it appears.

    ``daily`` and ``monthly`` hold the failing chance of a test done on each
    day, first axis the days 1 to 365. Going backwards from the annual test,
    the expected wait after the checks of day d is one day, plus the wait after
    day d + 1 if the tests of that day pass. Faults appear at a random time
    between two daily checks, half a day before the next on average, and the
    end-to-end tests fall at evenly spread phases of the month.
    """
    total = np.zeros(daily.shape[1:])
    for phase in (np.arange(PHASES) + 0.5) * MONTH_DAYS / PHASES:
        tests = set(np.ceil(phase + MONTH_DAYS * np.arange(12)).astype(int).tolist())
        wait = np.zeros(daily.shape[1:])
        for day in range(YEAR, 0, -1):
            passed = 1.0 - daily[day - 1]
            if day in tests:
                passed = passed * (1.0 - monthly[day - 1])
            # Day 365 holds the annual test: nothing is left to wait after it.
            wait = 1.0 + (passed * wait if day < YEAR else 0.0)
            total += wait
    return total / (PHASES * YEAR) - 0.5


def score(
    fixed: dict[str, np.ndarray],
    noise: dict[str, np.ndarray],
    scenario: tuple[float, float],
    baseline_runs: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return false alarms a year, chance of any in a year, and waits.

    Shapes (machines, limits), (machines, limits), (machines, faults, limits).
    """
    setup_mm, drift_mm = scenario
    baseline = (fixed["baseline"] + setup_mm * fixed["setup"]) / np.sqrt(baseline_runs)
    moved = drift_mm * fixed["drift"][None] * (KNOTS / YEAR)[:, None, None]
    moved = moved[:, :, None]
    daily_mean = fixed["daily"][None] - baseline[None, :, None] + moved
    e2e_mean = fixed["e2e"][None] + moved
    covariance = noise["daily"] + setup_mm**2 * np.eye(3)
    daily = by_day(exceedance(daily_mean, covariance, LIMITS_MM))
    monthly = by_day(exceedance(e2e_mean, noise["e2e"], np.array([E2E_LIMIT_MM])))
    alarms = daily[:, :, 0].sum(axis=0)
    any_alarm = 1.0 - np.prod(1.0 - daily[:, :, 0], axis=0)
    return alarms, any_alarm, mean_wait_days(daily[:, :, 1:], monthly[:, :, 1:])


def main() -> None:
    """Read the machines, score every scenario and limit, and write the result."""
    film_mm = load_studies_config(CONFIGS / "studies.yaml").measurement_chain
    chunks = [
        list(range(i, min(i + CHUNK, MACHINES))) for i in range(0, MACHINES, CHUNK)
    ]
    with ProcessPoolExecutor(WORKERS) as pool:
        parts = list(pool.map(read_machines, chunks))
        noise = {
            name: np.cov(
                np.concatenate([part[f"{name}_noise"] for part in parts])
                .reshape(-1, 3)
                .T
            )
            for name in ("daily", "e2e")
        }
        noise["e2e"] = noise["e2e"] + film_mm.film_sigma_mm**2 * np.eye(3)
        output: dict[str, Any] = {
            "machines": MACHINES,
            "limits_mm": LIMITS_MM.tolist(),
            "faults": list(SIZES),
            "daily_noise_sd_mm": np.sqrt(np.diag(noise["daily"])).tolist(),
            "e2e_noise_sd_mm": np.sqrt(np.diag(noise["e2e"])).tolist(),
            "scenarios": [],
        }
        for name, sizes in SCENARIOS.items():
            for runs in BASELINE_RUNS:
                scored = list(
                    pool.map(score, parts, repeat(noise), repeat(sizes), repeat(runs))
                )
                alarms, any_alarm, waits = (
                    np.concatenate([part[i] for part in scored]) for i in range(3)
                )
                mean_waits = waits.mean(axis=0)
                output["scenarios"].append(
                    {
                        "name": name,
                        "setup_mm": sizes[0],
                        "drift_mm": sizes[1],
                        "baseline_runs": runs,
                        "false_alarms_per_machine_year": alarms.mean(axis=0).tolist(),
                        "false_alarms_interval": [
                            machine_interval(column) for column in alarms.T
                        ],
                        "share_of_machine_years_with_an_alarm": any_alarm.mean(
                            axis=0
                        ).tolist(),
                        "first_200_machines_false_alarms": alarms[:200]
                        .mean(axis=0)
                        .tolist(),
                        "first_200_machines_wait_days": waits[:200]
                        .mean(axis=0)
                        .T.tolist(),
                        "mean_wait_days_all_faults": mean_waits.mean(axis=0).tolist(),
                        "mean_wait_days": {
                            key: mean_waits[i].tolist() for i, key in enumerate(SIZES)
                        },
                    }
                )
                print(f"{name}, baseline of {runs}: done", flush=True)
    OUTPUT.write_text(json.dumps(output, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
