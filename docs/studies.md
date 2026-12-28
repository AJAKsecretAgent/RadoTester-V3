# The studies

*Added on 26 December 2026. All numbers are simulated and describe this model, not any real machine.*

This page describes the studies in `src/radotester/studies/` and how to rerun them. They extend the work of the [whitepaper](whitepaper.md), which they supersede in three places:

- **Six tests, not five.** The monthly imager alignment check of TG-135.B is now modelled (`qa.checks.imager_alignment_check`). With it, the shift and the tilt of one imager, which passed the five other tests, are detected. The figures in `docs/assets/` and the data of the explorer were made with five tests and have not been regenerated.
- **A realistic end-to-end test.** Two errors of a real film test, planning and film reading, are added in `configs/studies.yaml` and fitted to a published long-term result. The sound machine now reads 0.40 ± 0.17 mm, not 0.19 mm.
- **A diagnoser without training data** outperforms the shipped network on the same test set.

## How to rerun

Every script reads `configs/` and writes to `results/`. Run them from the repository root with `uv run python`.

| Step | Command | Writes | Time on 14 workers |
|---|---|---|---|
| Readings of every test, one fault at a time | `scripts/run_readings.py single` | `readings_single.npy` | about 20 min alone |
| Coverage under every set of limits | `scripts/analyse_readings.py` | `summary_single.json`, `summary_single.txt`, `quiet_sizes.json` | seconds |
| Readings with two faults at once | `scripts/run_readings.py compound` | `readings_compound.npy` | about 25 min alone |
| Compound-fault summary | `scripts/analyse_compound.py` | `summary_compound.json` | seconds |
| What the survey can tell apart | `scripts/run_identifiability.py` | `identifiability.json`, `identifiability_extended.json` | 2 min |
| Three diagnosers compared | `scripts/run_diagnosis_studies.py` | `diagnosis.json` | about 1 h |
| Diagnosis without knowing the noise | `scripts/run_noise_study.py` | `noise_study.json` | 5 min |
| The extended survey | `scripts/run_design_study.py` | `design.json` | about 2 h (four fits of boosted trees) |
| Thresholds, intervals and leave-one-out tables | `scripts/make_coverage_tables.py` | `coverage_tables.json`, `docs/coverage_tables.md` | seconds |
| Daily and end-to-end checks repeated | `scripts/run_repeated_checks.py` | `repeated_checks.json` | 20 min |
| Daily limit swept, with set-up error and drift | `scripts/run_daily_limit_stress.py` | `daily_limit_stress.json` | 3 min |
| Diagnosis tables, accuracy cap and rank | `scripts/run_diagnosis_details.py` | `diagnosis_details.json`, `docs/diagnosis_tables.md` | 13 min |
| Diagnosis on real robot arm data | `scripts/run_ur5_validation.py`, `scripts/run_ur5_limits.py` | `ur5_validation.json`, `ur5_limits.json` | needs the UR5 data set |
| Was the network well trained | `scripts/check_network_training.py` | `network_training.json` | minutes |

The times were measured while several studies ran together, so they are rough.

## What each study does

**Readings engine** (`studies/readings.py`, `studies/suite.py`). The coverage analysis of the whitepaper stores pass or fail. This one stores the raw reading of every test on every machine: 300 machines, each with the sound condition and 17 faults at ten sizes. Any set of limits is applied afterwards, so the same table gives coverage under TG-135.B, under other guidelines and under tighter action levels, as well as false-failure rates, areas under the ROC curve, the days a fault stays on the machine and the coverage lost by what passes.

**Identifiability** (`studies/identifiability.py`). The node survey is linear in the 44 parameters of the error model to first order. The rank of its Jacobian says how much of the machine it sees; the overlap of the marks of two faults says whether any diagnoser can separate them.

**Model-based diagnoser** (`studies/physics.py`). The probability of a survey under each fault is computed from the linear model, the error budget and the fault catalogue. Nothing is trained. A variant estimates the measurement noise of each survey.

**Extended survey** (`SurveyDesign` in `studies/physics.py`, set in `configs/studies.yaml`). Two readings are added to the node survey: the radiation axis of 8 nodes read 200 mm beyond the target without image guidance, and the signed reading of the imager alignment check. They are design proposals, not published procedures.

## Results in brief

| Finding | Number |
|---|---|
| Sound machine, end-to-end offset | 0.40 ± 0.17 mm, 95th percentile 0.71 mm; no test fails in 300 runs under TG-135.B |
| Faults detected within their range by the six tests (95 % level) | 17 of 17 |
| Tests whose removal changes no detection threshold | end-to-end test, delivery QA (2 %/2 mm) |
| Faults first detected by the annual path verification | 9; at the smallest detected size they stay 148 to 177 days on average in a single pass, 89 to 171 days with the daily and end-to-end checks repeated (`results/repeated_checks.json`) |
| Faults first detected by the imager alignment check | 4; without it a 3 mm shift of one imager is not detected |
| End-to-end limit of 0.75 mm | 10 of 300 sound machines fail |
| Action levels: daily 0.5 mm, laser 0.5 mm, path 0.4 mm per node and 0.3 mm RMS | 11 faults detected at smaller sizes, 5 through the daily limit and 6 through the path limits; 2 of 300 sound machines fail (laser) |
| Daily action level of 0.5 mm alone, checks repeated | 7 of the 9 faults that wait for the annual test are found after 0.5 to 7 days on average; 89 false alarms in 200,000 daily checks of sound machines, 0.16 per machine-year (0.03 to 0.40) |
| Daily limit with a set-up error of 0.1 mm and a drift of 0.1 mm a year per axis | 0.5 mm gives 24.9 false alarms per machine-year with a baseline of one run and 3.2 with a baseline of ten; 0.6 mm with a baseline of ten gives 0.35 (0.31 to 0.39) and finds 7 of the 9 faults after 0.7 to 4.6 days on average. With both errors doubled, even 0.95 mm gives 1.5 or more |
| Rank of the node survey | 30 of 44 parameters; 36 with the extended survey |
| Fault pairs with identical marks on the node survey | tool offset and tool tilt; shift of both imagers and registration bias |
| Exact fault named, 9000 held-out surveys | model-based 88.2 %, network 83.4 %, boosted trees 82.7 % |
| The same with the extended survey | model-based 96.5 % (fault among the first two answers in 99.5 %); network refitted on it 91.4 %, boosted trees refitted on it 90.9 % |
| Survey noise changed from 0.05 to 0.4 mm | model-based with estimated noise 87.6 to 88.5 %; network down to 74.7 %; trees down to 37.2 %; model-based with fixed noise down to 10.8 % |
| Two faults, each at half the size the suite detects alone | the suite fails in 63 % of trials on average over 136 pairs, against 28 % for one fault alone; 5 pairs reach the 95 % level |
| Two faults, each at three quarters of that size | 95 % on average; 97 of 136 pairs reach the 95 % level; tool offset with tool tilt is the least detected (62 %) |
| Diagnosing two faults at once | a fault is flagged in 99.9 %; both faults are the first two answers in 7 % (model-based), 12 % (network), 28 % (trees) |

The network score of 83.4 % is from a refit in `scripts/run_diagnosis_studies.py` with the shipped settings; the shipped model reads 83.3 % on the same test set.

## What these studies do not show

- Every size in the error budget, the fault ranges and the survey noise is an assumption. The end-to-end result of the sound machine was fitted to one publication (Pantelis et al. 2018, read from its abstract).
- The model-based diagnoser is the weakest of the three at naming both of two simultaneous faults, and it fails if it is given the wrong noise and not allowed to estimate it.
- The size and the straight-line form of the drift in the daily limit sweep are assumptions; no published value was found. The set-up error is close to the scatter of published daily film checks.
- The extended readings have not been shown to be practical in a treatment room.
- One target size (15 mm radius) and one plan were simulated; small targets were not.
- No medical physicist has reviewed the model, and no real QA record has been compared with it.
