"""Score the extended survey and write ``results/design.json``.

The node survey leaves two pairs of faults with the same mark. The extended
survey of ``configs/studies.yaml`` adds the radiation axis of a few nodes
read at a second distance and the signed alignment of the imagers. Here the
machines of the classifier's frozen test set are surveyed again with the
additional readings, and the model-based diagnoser is scored with none,
either and both of them. Boosted trees fitted to the extended survey of the
training machines show what a learned diagnoser gains.
"""

import importlib.util
import json
import time
from pathlib import Path
from typing import Any

import numpy as np
from sklearn.ensemble import HistGradientBoostingClassifier

from radotester.diagnose.dataset import data_source, set_seeds
from radotester.diagnose.settings import load_diagnosis_settings
from radotester.simulation import load_simulator
from radotester.studies.config import load_studies_config
from radotester.studies.physics import physics_diagnoser
from radotester.studies.surveys import DesignedSource, designed_surveys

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

# Child of the classifier's root seed that seeds the noise estimate here.
NOISE_CHILD = 40


def main() -> None:
    """Survey the machines again, score every design and write the results."""
    simulator = load_simulator(CONFIG_DIR)
    settings = load_diagnosis_settings(CONFIG_DIR)
    studies = load_studies_config(CONFIG_DIR / "studies.yaml")
    source = data_source(simulator, settings)
    keys = list(source.class_keys)
    design = studies.survey_design.design(len(simulator.room.nodes))
    origin = DesignedSource(source, design)
    sizes = settings.config.data.full
    seeds = set_seeds(settings.config.seed)
    started = time.time()

    def drawn(name: str, seed: Any, per_class: int) -> dict[str, np.ndarray]:
        def make() -> dict[str, np.ndarray]:
            rows, labels, fractions = designed_surveys(
                origin, seed, per_class, settings.run
            )
            return {"X": rows, "y": labels, "fraction": fractions}

        return common._cached(name, make)

    train = drawn("train_extended", seeds[0], sizes.train_per_class)
    test = drawn("test_extended", seeds[2], sizes.test_per_class)
    print(f"sets ready after {time.time() - started:.0f} s", flush=True)

    plain = source.layout.size
    far = plain + 2 * len(design.far_nodes)
    total = test["X"].shape[1]
    survey = np.arange(plain)
    designs = {
        "node survey": survey,
        "with the far readings": np.arange(far),
        "with the imager alignment": np.concatenate([survey, np.arange(far, total)]),
        "extended survey": np.arange(total),
    }
    noise_seed = np.random.SeedSequence(settings.config.seed).spawn(NOISE_CHILD + 1)[
        NOISE_CHILD
    ]
    full = physics_diagnoser(
        source,
        settings.faults,
        common.GRIDS,
        common.NOISE_DRAWS,
        np.random.default_rng(noise_seed),
        design,
    )
    results: dict[str, Any] = {
        "classes": keys,
        "design": {
            "far_nodes": list(design.far_nodes),
            "far_offset_mm": design.far_offset_mm,
            "alignment": design.alignment,
        },
        "physics": {},
        "trees": {},
    }
    for name, columns in designs.items():
        probabilities, _ = common._physics_probabilities(
            full.reduced(columns), test["X"][:, columns]
        )
        results["physics"][name] = common._score(probabilities, test["y"], keys)
        trees = HistGradientBoostingClassifier(
            random_state=settings.config.model.random_state
        ).fit(train["X"][:, columns], train["y"])
        results["trees"][name] = common._score(
            trees.predict_proba(test["X"][:, columns]), test["y"], keys
        )
        print(
            f"{name:28s} physics {results['physics'][name]['exact']['share']:.4f} "
            f"top two {results['physics'][name]['top_two']['share']:.4f}   "
            f"trees {results['trees'][name]['exact']['share']:.4f} "
            f"after {time.time() - started:.0f} s",
            flush=True,
        )
    for key, recall in results["physics"]["extended survey"]["recall"].items():
        print(f"  {key:26s} {recall:.3f}", flush=True)
    (RESULTS_DIR / "design.json").write_text(
        json.dumps(results, indent=1), encoding="utf-8"
    )


if __name__ == "__main__":
    main()
