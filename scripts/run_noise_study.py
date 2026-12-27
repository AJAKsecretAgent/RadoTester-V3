"""Score the model-based diagnoser when it is not told the measurement noise.

The surveys of the noise sweep of ``scripts/run_diagnosis_studies.py`` (kept
in ``results/cache``) are read again by a diagnoser that chooses, for each
survey, the measurement noise under which the survey is most probable.
The result goes to ``results/noise_study.json``.
"""

import importlib.util
import json
from pathlib import Path
from typing import Any

import numpy as np
from scipy.special import logsumexp

from radotester.diagnose.dataset import data_source
from radotester.diagnose.settings import load_diagnosis_settings
from radotester.simulation import load_simulator
from radotester.studies.physics import evidence_at_unknown_noise, physics_diagnoser

ROOT = Path(__file__).resolve().parent.parent
CONFIG_DIR = ROOT / "configs"
RESULTS_DIR = ROOT / "results"

_spec = importlib.util.spec_from_file_location(
    "run_diagnosis_studies", ROOT / "scripts" / "run_diagnosis_studies.py"
)
if _spec is None or _spec.loader is None:
    raise ImportError("scripts/run_diagnosis_studies.py cannot be loaded")
common = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(common)

# Noise levels the diagnoser may choose from, as multiples of the nominal.
CANDIDATES = (0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0)
NOISE_CHILD = 41


def main() -> None:
    """Read the cached surveys of the sweep and write the scores."""
    simulator = load_simulator(CONFIG_DIR)
    settings = load_diagnosis_settings(CONFIG_DIR)
    source = data_source(simulator, settings)
    keys = list(source.class_keys)
    seed = np.random.SeedSequence(settings.config.seed).spawn(NOISE_CHILD + 1)[-1]
    diagnoser = physics_diagnoser(
        source,
        settings.faults,
        common.GRIDS,
        common.NOISE_DRAWS,
        np.random.default_rng(seed),
    )
    results: dict[str, Any] = {"candidates": list(CANDIDATES), "sweep": {}}
    for factor in common.NOISE_FACTORS:
        with np.load(common.CACHE_DIR / f"noise_{factor}.npz") as stored:
            features, labels = stored["X"], stored["y"]
        evidence, chosen = evidence_at_unknown_noise(diagnoser, features, CANDIDATES)
        probabilities = np.exp(evidence - logsumexp(evidence, axis=1, keepdims=True))
        score = common._score(probabilities, labels, keys)
        score["median_chosen_factor"] = float(np.median(chosen))
        results["sweep"][str(factor)] = score
        print(
            f"noise x{factor}: exact {score['exact']['share']:.4f}, "
            f"chosen factor {np.median(chosen):g}",
            flush=True,
        )
    (RESULTS_DIR / "noise_study.json").write_text(
        json.dumps(results, indent=1), encoding="utf-8"
    )


if __name__ == "__main__":
    main()
