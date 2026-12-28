# RadoTester

**Break a simulated radiosurgery machine and see which routine QA tests notice.**

RadoTester is an open-source Python simulator of a generic robotic radiosurgery machine. It puts one of 17 faults into the machine, runs the six routine quality assurance (QA) tests of AAPM TG-135.B, and measures which faults each test catches, how small, and how soon. It then names the fault from a survey of the beam positions.

> **Research simulation, not clinical software.** Every number describes this model, not a real machine or patient.

<p align="center">
  <img src="docs/explorer/screens/stage.gif" width="85%" alt="Animated explorer: a six-joint arm with a faulty joint 1 encoder delivers its beams 1.57 mm off plan while the routine tests report pass or fail">
</p>

## Main results

| Question | Simulated result |
|---|---|
| Does a sound machine pass? | Yes: 0 of 300 machines fail a test in one pass |
| Which faults are detected? | All 17, within the ranges studied |
| What waits longest? | Nine faults wait for the annual test: 89 to 171 days on average at their smallest detectable size |
| What does a tighter daily limit gain? | A limit of 0.6 mm in place of 0.95 mm finds seven of the nine after 1 to 5 days on average, at 0.35 false alarms a year, with set-up error and drift added and a ten-run baseline. At 0.5 mm there are 3.2 false alarms a year |
| Can the fault be named? | Model-based diagnoser, no training data: 88.2 % of 9,000 surveys, 96.5 % with extra readings (neural network 83.4 %, boosted trees 82.7 % on the standard survey) |

[docs/studies.md](docs/studies.md) lists every result with the script that makes it.

## Quick start

Needs Python 3.11 or newer and [uv](https://docs.astral.sh/uv/).

```bash
git clone https://github.com/AJAKsecretAgent/RadoTester-V3.git
cd RadoTester-V3
uv sync
```

| Command | What it does |
|---|---|
| `make explorer` | Interactive explorer at http://127.0.0.1:8765/ |
| `make app` | Local Streamlit dashboard |
| `make test` | Test suite |
| `make lint`, `make typecheck` | Style and strict type checks |
| `make figures`, `make explorer-data` | Rebuild the figures and the explorer's data |

Without `make`, run the `uv run ...` line of the same name in the [Makefile](Makefile). The dashboard's optional assistant needs an `ANTHROPIC_API_KEY`; nothing else does.

## Layout

| Path | Contents |
|---|---|
| `src/radotester/` | The simulator, QA tests, coverage analysis and diagnosers |
| `configs/` | Every assumption as YAML, with its source or marked `TODO(verify)` |
| `scripts/`, `results/` | The studies and their stored output |
| `app/`, `docs/explorer/` | The dashboard and the explorer |
| `tests/` | Unit and property-based tests |
| `docs/` | [Studies](docs/studies.md), [coverage tables](docs/coverage_tables.md), [diagnosis tables](docs/diagnosis_tables.md), [conventions](docs/frames.md), [whitepaper](docs/whitepaper.md), [model card](docs/model_card.md) |

The explorer, the whitepaper and the figures in `docs/assets/` show the first version, with five tests. Where they differ, the studies are current.

## Limitations

- The machine is generic and the dose model geometric: no scatter, tissue differences or target motion.
- Error sizes and fault ranges are assumptions, and nothing has been checked on a clinical machine.
- The diagnosers name single faults. With two at once they flag the machine but rarely name both.

## Credits

Designed by Ajay Vinjamuri; implemented with an AI coding assistant (Claude Code). MIT licence, see [LICENSE](LICENSE).
