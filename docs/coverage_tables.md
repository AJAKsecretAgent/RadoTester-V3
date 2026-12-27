# Coverage tables

Written by `scripts/make_coverage_tables.py` from the stored readings; do not edit by hand.
300 simulated machines; a test, or the suite, detects a fault at a size when it fails on at least 95% of them. Limits are TG-135.B unless stated. Intervals are 95% Wilson score intervals.

## Fault ranges

No range has an external source. `configs/faults.yaml` says of all of them:

> These ranges are this project's choice and are NOT tolerances, specifications or measured values of any machine.

> Each was set so that the fault, alone on an otherwise error-free machine, fails at least one QA test at the end of its range in most of the ways it can occur.

The ranges were thus chosen with detection at their end in view, so "every fault detected within its range" is partly built in. What the study measures is where in the range detection starts.

| Fault | Largest size | Grid (10 sizes) | Added by the config |
| --- | --- | --- | --- |
| encoder offset, joint 1 | 2 mrad | 0.2, 0.4, 0.6, 0.8, 1, 1.2, 1.4, 1.6, 1.8, 2 | nothing |
| encoder offset, joint 2 | 2 mrad | 0.2, 0.4, 0.6, 0.8, 1, 1.2, 1.4, 1.6, 1.8, 2 | nothing |
| encoder offset, joint 3 | 2 mrad | 0.2, 0.4, 0.6, 0.8, 1, 1.2, 1.4, 1.6, 1.8, 2 | nothing |
| encoder offset, joint 4 | 2 mrad | 0.2, 0.4, 0.6, 0.8, 1, 1.2, 1.4, 1.6, 1.8, 2 | nothing |
| encoder offset, joint 5 | 2 mrad | 0.2, 0.4, 0.6, 0.8, 1, 1.2, 1.4, 1.6, 1.8, 2 | nothing |
| encoder offset, joint 6 | 2 mrad | 0.2, 0.4, 0.6, 0.8, 1, 1.2, 1.4, 1.6, 1.8, 2 | nothing |
| thermal growth of the links | 30 K | 3, 6, 9, 12, 15, 18, 21, 24, 27, 30 | "A rise of 10 K moves the beams of this arm by about 0.24 mm, which no test of the suite fails; the range is widened to 30 K (about 0.73 mm at the worst node) so that its end is detected by the path verification." |
| length change of one link | 2 mm | 0.2, 0.4, 0.6, 0.8, 1, 1.2, 1.4, 1.6, 1.8, 2 | nothing |
| tool offset | 2 mm | 0.2, 0.4, 0.6, 0.8, 1, 1.2, 1.4, 1.6, 1.8, 2 | nothing |
| tool tilt | 2 mrad | 0.2, 0.4, 0.6, 0.8, 1, 1.2, 1.4, 1.6, 1.8, 2 | nothing |
| stale path calibration | 1 fraction | 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1 | "m = 1 is a calibration that corrects nothing." |
| shift of one imager | 3 mm | 0.3, 0.6, 0.9, 1.2, 1.5, 1.8, 2.1, 2.4, 2.7, 3 | nothing |
| shift of both imagers | 3 mm | 0.3, 0.6, 0.9, 1.2, 1.5, 1.8, 2.1, 2.4, 2.7, 3 | nothing |
| tilt of one imager | 2 mrad | 0.2, 0.4, 0.6, 0.8, 1, 1.2, 1.4, 1.6, 1.8, 2 | nothing |
| tilt of both imagers | 2 mrad | 0.2, 0.4, 0.6, 0.8, 1, 1.2, 1.4, 1.6, 1.8, 2 | nothing |
| registration noise | 2 mm | 0.2, 0.4, 0.6, 0.8, 1, 1.2, 1.4, 1.6, 1.8, 2 | "only the two-beam check on the ball target fails, in most runs and not in all (tests/test_faults.py states the measured rates). The range is not widened to hide this." |
| registration bias | 2 mm | 0.2, 0.4, 0.6, 0.8, 1, 1.2, 1.4, 1.6, 1.8, 2 | nothing |

## Faults of the annual test

Faults that only the path verification detects at the smallest size the suite detects. The shares are of machines on which the daily and the end-to-end test fail in one pass at that size. The last columns give the size from which other tests detect the fault.

| Fault | Smallest detected | Daily fails | End-to-end fails | Daily detects from | End-to-end detects from | Any test but path from |
| --- | --- | --- | --- | --- | --- | --- |
| encoder offset, joint 1 | 0.4 mrad | 0.0% | 15.0% | 1 | 1 | 0.8 |
| encoder offset, joint 2 | 0.6 mrad | 0.3% | 15.3% | 1.2 | 1.4 | 1 |
| encoder offset, joint 3 | 0.4 mrad | 0.0% | 3.0% | never | 1.6 | 1.6 |
| encoder offset, joint 4 | 0.6 mrad | 0.0% | 4.0% | 1.4 | 2 | 1.4 |
| encoder offset, joint 5 | 0.6 mrad | 6.0% | 0.7% | 1 | never | 1 |
| encoder offset, joint 6 | 0.6 mrad | 4.0% | 0.0% | 1 | never | 1 |
| thermal growth of the links | 21 K | 0.0% | 6.0% | never | never | never |
| length change of one link | 0.6 mm | 0.3% | 8.7% | 1.8 | 1.8 | 1.4 |
| stale path calibration | 0.2 fraction | 8.7% | 14.0% | never | 1 | 0.7 |

## What a false fail counts

Each of the 300 sound machines goes through the suite once: every test is run one time. A false fail is a machine that fails at least one test in that single pass. It is not a rate per day or per year.

Upper bounds on a rate after 0 of 300: Wilson, two-sided 1.26%; Clopper-Pearson, two-sided 1.22%; Clopper-Pearson, one-sided 0.99%.

| Limit set | False fails | Share (interval) | Tests that cause them |
| --- | --- | --- | --- |
| TG-135.B | 0 / 300 | 0.0% (0.0% to 1.3%) | none |
| TG-135.B, path by RMS alone | 0 / 300 | 0.0% (0.0% to 1.3%) | none |
| MPPG 9.b | 0 / 300 | 0.0% (0.0% to 1.3%) | none |
| CPQR tolerance level | 10 / 300 | 3.3% (1.8% to 6.0%) | end to end |
| TG-135.B, gamma 2 % / 1 mm | 0 / 300 | 0.0% (0.0% to 1.3%) | none |
| Action levels | 2 / 300 | 0.7% (0.2% to 2.4%) | laser coincidence |

### A year of tests, Action levels

Naive: the share per run times the runs in a year, every run taken as a new, independent draw. The laser check and the path verification have no noise per run in the simulator, so a machine that fails one of them fails it at every run until it is adjusted.

| Test | False fails | Runs a year | Naive a year | Upper bound |
| --- | --- | --- | --- | --- |
| ball target | 0 / 300 | 365 | 0.00 | 4.61 |
| end to end | 0 / 300 | 12 | 0.00 | 0.15 |
| laser coincidence | 2 / 300 | 4 | 0.03 | 0.10 |
| path verification | 0 / 300 | 1 | 0.00 | 0.01 |
| delivery qa | 0 / 300 | 12 | 0.00 | 0.15 |
| imager alignment | 0 / 300 | 12 | 0.00 | 0.15 |

The 300 passes alone therefore leave several false daily alarms per machine and year open. The size of the readings says more, by extrapolation: the largest daily reading of a sound machine was 0.42 mm against the 0.5 mm limit, and a Maxwell distribution fitted to the readings gives about 0.03 false alarms a year. That number holds the simulated noise alone, not setup error or drift.

### Which limit does the work in Action levels

The set tightens three tests at once; here each is tightened alone in the TG-135.B set. Smaller: faults whose suite threshold falls.

| Limits | False fails / 300 | Smaller | Which |
| --- | --- | --- | --- |
| TG-135.B | 0 | 0 | none |
| Daily limit alone | 0 | 5 | tool offset, tool tilt, imager shift one, registration noise, registration bias |
| Laser limit alone | 2 | 2 | tool offset, tool tilt |
| Path limits alone | 0 | 6 | encoder offset joint 2, encoder offset joint 4, encoder offset joint 5, encoder offset joint 6, thermal expansion, link length |
| Action levels | 2 | 11 | encoder offset joint 2, encoder offset joint 4, encoder offset joint 5, encoder offset joint 6, thermal expansion, link length, tool offset, tool tilt, imager shift one, registration noise, registration bias |

Mean days to the first failing test, at the size where the TG-135.B suite first detects the fault. One pass per machine decides which tests count as failing, so the chance that a repeated daily or monthly test fails on a later run is left out.

| Fault | TG-135.B | Daily limit alone | Laser limit alone | Path limits alone | Action levels |
| --- | --- | --- | --- | --- | --- |
| encoder offset, joint 1 | 156.5 | 33.9 | 155.6 | 157.4 | 33.9 |
| encoder offset, joint 2 | 156.2 | 11.5 | 155.3 | 156.2 | 11.5 |
| encoder offset, joint 3 | 177.5 | 175.7 | 176.6 | 177.5 | 174.7 |
| encoder offset, joint 4 | 175.8 | 72.4 | 174.9 | 175.8 | 71.9 |
| encoder offset, joint 5 | 170.5 | 2.3 | 169.6 | 170.5 | 2.3 |
| encoder offset, joint 6 | 175.2 | 1.7 | 174.3 | 175.2 | 1.7 |
| thermal growth of the links | 172.0 | 72.3 | 171.0 | 172.4 | 73.7 |
| length change of one link | 167.4 | 36.9 | 166.5 | 167.4 | 36.9 |
| tool offset | 1.5 | 0.5 | 2.6 | 1.5 | 0.5 |
| tool tilt | 2.4 | 0.5 | 3.8 | 2.4 | 0.5 |
| stale path calibration | 147.5 | 64.4 | 146.6 | 147.7 | 64.7 |
| shift of one imager | 5.0 | 1.0 | 5.0 | 5.0 | 1.0 |
| shift of both imagers | 9.6 | 0.5 | 9.6 | 9.6 | 0.5 |
| tilt of one imager | 3.2 | 0.9 | 3.2 | 3.2 | 0.9 |
| tilt of both imagers | 12.0 | 2.9 | 12.0 | 12.0 | 2.9 |
| registration noise | 0.6 | 0.5 | 0.6 | 0.6 | 0.5 |
| registration bias | 0.6 | 0.5 | 0.6 | 0.6 | 0.5 |

## Suite thresholds with one test left out

Bold where leaving the test out changes the threshold.

| Fault | All six | No ball target | No end to end | No laser coincidence | No path verification | No delivery qa | No imager alignment |
| --- | --- | --- | --- | --- | --- | --- | --- |
| encoder offset, joint 1 | 0.4 mrad | 0.4 | 0.4 | 0.4 | **0.8** | 0.4 | 0.4 |
| encoder offset, joint 2 | 0.6 mrad | 0.6 | 0.6 | 0.6 | **1** | 0.6 | 0.6 |
| encoder offset, joint 3 | 0.4 mrad | 0.4 | 0.4 | 0.4 | **1.6** | 0.4 | 0.4 |
| encoder offset, joint 4 | 0.6 mrad | 0.6 | 0.6 | 0.6 | **1.4** | 0.6 | 0.6 |
| encoder offset, joint 5 | 0.6 mrad | 0.6 | 0.6 | 0.6 | **1** | 0.6 | 0.6 |
| encoder offset, joint 6 | 0.6 mrad | 0.6 | 0.6 | 0.6 | **1** | 0.6 | 0.6 |
| thermal growth of the links | 21 K | 21 | 21 | 21 | **never** | 21 | 21 |
| length change of one link | 0.6 mm | 0.6 | 0.6 | 0.6 | **1.4** | 0.6 | 0.6 |
| tool offset | 1 mm | **1.2** | 1 | 1 | 1 | 1 | 1 |
| tool tilt | 1.2 mrad | **1.6** | 1.2 | **1.4** | 1.2 | 1.2 | 1.2 |
| stale path calibration | 0.2 fraction | 0.2 | 0.2 | 0.2 | **0.7** | 0.2 | 0.2 |
| shift of one imager | 1.8 mm | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 | **never** |
| shift of both imagers | 0.9 mm | 0.9 | 0.9 | 0.9 | 0.9 | 0.9 | **1.2** |
| tilt of one imager | 1 mrad | 1 | 1 | 1 | 1 | 1 | **2** |
| tilt of both imagers | 0.4 mrad | 0.4 | 0.4 | 0.4 | 0.4 | 0.4 | **1.4** |
| registration noise | 1.8 mm | **never** | 1.8 | 1.8 | 1.8 | 1.8 | 1.8 |
| registration bias | 1.2 mm | **1.4** | 1.2 | 1.2 | 1.2 | 1.2 | 1.2 |

## Grid sizes around every threshold

Sizes: the last not detected / the first detected. Clear: both intervals lie clear of 95%; where they do not, more machines could move the threshold by a step or more. Size 0 is the sound machine.

| Fault | Test | Sizes | Share below | Share at threshold | Clear |
| --- | --- | --- | --- | --- | --- |
| encoder offset, joint 1 (mrad) | suite | 0.2 / 0.4 | 8.0% (5.4% to 11.6%) | 96.7% (94.0% to 98.2%) | no |
| encoder offset, joint 1 (mrad) | ball target | 0.8 / 1 | 94.3% (91.1% to 96.4%) | 100.0% (98.7% to 100.0%) | no |
| encoder offset, joint 1 (mrad) | end to end | 0.8 / 1 | 82.3% (77.6% to 86.2%) | 99.0% (97.1% to 99.7%) | yes |
| encoder offset, joint 1 (mrad) | laser coincidence | never | at largest size: 0.0% (0.0% to 1.3%) |  |  |
| encoder offset, joint 1 (mrad) | path verification | 0.2 / 0.4 | 6.0% (3.8% to 9.3%) | 96.7% (94.0% to 98.2%) | no |
| encoder offset, joint 1 (mrad) | delivery qa | never | at largest size: 88.3% (84.2% to 91.5%) |  |  |
| encoder offset, joint 1 (mrad) | imager alignment | never | at largest size: 0.0% (0.0% to 1.3%) |  |  |
| encoder offset, joint 2 (mrad) | suite | 0.4 / 0.6 | 72.0% (66.7% to 76.8%) | 100.0% (98.7% to 100.0%) | yes |
| encoder offset, joint 2 (mrad) | ball target | 1 / 1.2 | 89.7% (85.7% to 92.6%) | 99.7% (98.1% to 99.9%) | yes |
| encoder offset, joint 2 (mrad) | end to end | 1.2 / 1.4 | 93.0% (89.5% to 95.4%) | 98.7% (96.6% to 99.5%) | no |
| encoder offset, joint 2 (mrad) | laser coincidence | never | at largest size: 0.0% (0.0% to 1.3%) |  |  |
| encoder offset, joint 2 (mrad) | path verification | 0.4 / 0.6 | 71.3% (66.0% to 76.2%) | 100.0% (98.7% to 100.0%) | yes |
| encoder offset, joint 2 (mrad) | delivery qa | never | at largest size: 31.3% (26.3% to 36.8%) |  |  |
| encoder offset, joint 2 (mrad) | imager alignment | never | at largest size: 0.0% (0.0% to 1.3%) |  |  |
| encoder offset, joint 3 (mrad) | suite | 0.2 / 0.4 | 29.7% (24.8% to 35.1%) | 100.0% (98.7% to 100.0%) | yes |
| encoder offset, joint 3 (mrad) | ball target | never | at largest size: 2.3% (1.1% to 4.7%) |  |  |
| encoder offset, joint 3 (mrad) | end to end | 1.4 / 1.6 | 88.3% (84.2% to 91.5%) | 96.3% (93.6% to 97.9%) | no |
| encoder offset, joint 3 (mrad) | laser coincidence | never | at largest size: 0.0% (0.0% to 1.3%) |  |  |
| encoder offset, joint 3 (mrad) | path verification | 0.2 / 0.4 | 29.7% (24.8% to 35.1%) | 100.0% (98.7% to 100.0%) | yes |
| encoder offset, joint 3 (mrad) | delivery qa | never | at largest size: 3.0% (1.6% to 5.6%) |  |  |
| encoder offset, joint 3 (mrad) | imager alignment | never | at largest size: 0.0% (0.0% to 1.3%) |  |  |
| encoder offset, joint 4 (mrad) | suite | 0.4 / 0.6 | 66.3% (60.8% to 71.4%) | 100.0% (98.7% to 100.0%) | yes |
| encoder offset, joint 4 (mrad) | ball target | 1.2 / 1.4 | 80.3% (75.5% to 84.4%) | 99.3% (97.6% to 99.8%) | yes |
| encoder offset, joint 4 (mrad) | end to end | 1.8 / 2 | 92.7% (89.1% to 95.1%) | 98.3% (96.2% to 99.3%) | no |
| encoder offset, joint 4 (mrad) | laser coincidence | never | at largest size: 0.0% (0.0% to 1.3%) |  |  |
| encoder offset, joint 4 (mrad) | path verification | 0.4 / 0.6 | 66.3% (60.8% to 71.4%) | 100.0% (98.7% to 100.0%) | yes |
| encoder offset, joint 4 (mrad) | delivery qa | never | at largest size: 0.0% (0.0% to 1.3%) |  |  |
| encoder offset, joint 4 (mrad) | imager alignment | never | at largest size: 0.0% (0.0% to 1.3%) |  |  |
| encoder offset, joint 5 (mrad) | suite | 0.4 / 0.6 | 67.3% (61.8% to 72.4%) | 100.0% (98.7% to 100.0%) | yes |
| encoder offset, joint 5 (mrad) | ball target | 0.8 / 1 | 66.0% (60.5% to 71.1%) | 99.7% (98.1% to 99.9%) | yes |
| encoder offset, joint 5 (mrad) | end to end | never | at largest size: 27.7% (22.9% to 33.0%) |  |  |
| encoder offset, joint 5 (mrad) | laser coincidence | never | at largest size: 0.0% (0.0% to 1.3%) |  |  |
| encoder offset, joint 5 (mrad) | path verification | 0.4 / 0.6 | 67.3% (61.8% to 72.4%) | 100.0% (98.7% to 100.0%) | yes |
| encoder offset, joint 5 (mrad) | delivery qa | never | at largest size: 0.0% (0.0% to 1.3%) |  |  |
| encoder offset, joint 5 (mrad) | imager alignment | never | at largest size: 0.0% (0.0% to 1.3%) |  |  |
| encoder offset, joint 6 (mrad) | suite | 0.4 / 0.6 | 79.3% (74.4% to 83.5%) | 100.0% (98.7% to 100.0%) | yes |
| encoder offset, joint 6 (mrad) | ball target | 0.8 / 1 | 60.3% (54.7% to 65.7%) | 99.7% (98.1% to 99.9%) | yes |
| encoder offset, joint 6 (mrad) | end to end | never | at largest size: 4.7% (2.8% to 7.7%) |  |  |
| encoder offset, joint 6 (mrad) | laser coincidence | never | at largest size: 0.0% (0.0% to 1.3%) |  |  |
| encoder offset, joint 6 (mrad) | path verification | 0.4 / 0.6 | 79.3% (74.4% to 83.5%) | 100.0% (98.7% to 100.0%) | yes |
| encoder offset, joint 6 (mrad) | delivery qa | never | at largest size: 0.0% (0.0% to 1.3%) |  |  |
| encoder offset, joint 6 (mrad) | imager alignment | never | at largest size: 0.0% (0.0% to 1.3%) |  |  |
| thermal growth of the links (K) | suite | 18 / 21 | 57.7% (52.0% to 63.1%) | 95.3% (92.3% to 97.2%) | no |
| thermal growth of the links (K) | ball target | never | at largest size: 1.3% (0.5% to 3.4%) |  |  |
| thermal growth of the links (K) | end to end | never | at largest size: 21.0% (16.8% to 26.0%) |  |  |
| thermal growth of the links (K) | laser coincidence | never | at largest size: 0.0% (0.0% to 1.3%) |  |  |
| thermal growth of the links (K) | path verification | 18 / 21 | 56.7% (51.0% to 62.2%) | 95.3% (92.3% to 97.2%) | no |
| thermal growth of the links (K) | delivery qa | never | at largest size: 0.0% (0.0% to 1.3%) |  |  |
| thermal growth of the links (K) | imager alignment | never | at largest size: 0.0% (0.0% to 1.3%) |  |  |
| length change of one link (mm) | suite | 0.4 / 0.6 | 54.0% (48.3% to 59.6%) | 100.0% (98.7% to 100.0%) | yes |
| length change of one link (mm) | ball target | 1.6 / 1.8 | 93.0% (89.5% to 95.4%) | 98.7% (96.6% to 99.5%) | no |
| length change of one link (mm) | end to end | 1.6 / 1.8 | 94.0% (90.7% to 96.2%) | 98.0% (95.7% to 99.1%) | no |
| length change of one link (mm) | laser coincidence | never | at largest size: 0.0% (0.0% to 1.3%) |  |  |
| length change of one link (mm) | path verification | 0.4 / 0.6 | 53.0% (47.4% to 58.6%) | 100.0% (98.7% to 100.0%) | yes |
| length change of one link (mm) | delivery qa | never | at largest size: 7.3% (4.9% to 10.9%) |  |  |
| length change of one link (mm) | imager alignment | never | at largest size: 0.0% (0.0% to 1.3%) |  |  |
| tool offset (mm) | suite | 0.8 / 1 | 59.7% (54.0% to 65.1%) | 97.3% (94.8% to 98.6%) | no |
| tool offset (mm) | ball target | 0.8 / 1 | 53.0% (47.4% to 58.6%) | 95.0% (91.9% to 96.9%) | no |
| tool offset (mm) | end to end | never | at largest size: 68.0% (62.5% to 73.0%) |  |  |
| tool offset (mm) | laser coincidence | 1 / 1.2 | 53.3% (47.7% to 58.9%) | 95.0% (91.9% to 96.9%) | no |
| tool offset (mm) | path verification | never | at largest size: 0.0% (0.0% to 1.3%) |  |  |
| tool offset (mm) | delivery qa | never | at largest size: 0.0% (0.0% to 1.3%) |  |  |
| tool offset (mm) | imager alignment | never | at largest size: 0.0% (0.0% to 1.3%) |  |  |
| tool tilt (mrad) | suite | 1 / 1.2 | 63.3% (57.7% to 68.6%) | 96.7% (94.0% to 98.2%) | no |
| tool tilt (mrad) | ball target | 1.2 / 1.4 | 92.0% (88.4% to 94.6%) | 100.0% (98.7% to 100.0%) | yes |
| tool tilt (mrad) | end to end | never | at largest size: 51.3% (45.7% to 56.9%) |  |  |
| tool tilt (mrad) | laser coincidence | 1.4 / 1.6 | 81.0% (76.2% to 85.0%) | 99.0% (97.1% to 99.7%) | yes |
| tool tilt (mrad) | path verification | never | at largest size: 0.0% (0.0% to 1.3%) |  |  |
| tool tilt (mrad) | delivery qa | never | at largest size: 0.0% (0.0% to 1.3%) |  |  |
| tool tilt (mrad) | imager alignment | never | at largest size: 0.0% (0.0% to 1.3%) |  |  |
| stale path calibration (fraction) | suite | 0.1 / 0.2 | 53.7% (48.0% to 59.2%) | 99.3% (97.6% to 99.8%) | yes |
| stale path calibration (fraction) | ball target | never | at largest size: 94.7% (91.5% to 96.7%) |  |  |
| stale path calibration (fraction) | end to end | 0.9 / 1 | 93.3% (89.9% to 95.6%) | 95.7% (92.7% to 97.5%) | no |
| stale path calibration (fraction) | laser coincidence | never | at largest size: 0.0% (0.0% to 1.3%) |  |  |
| stale path calibration (fraction) | path verification | 0.1 / 0.2 | 53.7% (48.0% to 59.2%) | 99.3% (97.6% to 99.8%) | yes |
| stale path calibration (fraction) | delivery qa | never | at largest size: 48.7% (43.1% to 54.3%) |  |  |
| stale path calibration (fraction) | imager alignment | never | at largest size: 0.0% (0.0% to 1.3%) |  |  |
| shift of one imager (mm) | suite | 1.5 / 1.8 | 94.7% (91.5% to 96.7%) | 96.0% (93.1% to 97.7%) | no |
| shift of one imager (mm) | ball target | never | at largest size: 91.3% (87.6% to 94.0%) |  |  |
| shift of one imager (mm) | end to end | never | at largest size: 90.7% (86.8% to 93.5%) |  |  |
| shift of one imager (mm) | laser coincidence | never | at largest size: 0.0% (0.0% to 1.3%) |  |  |
| shift of one imager (mm) | path verification | never | at largest size: 0.0% (0.0% to 1.3%) |  |  |
| shift of one imager (mm) | delivery qa | never | at largest size: 17.7% (13.8% to 22.4%) |  |  |
| shift of one imager (mm) | imager alignment | 1.5 / 1.8 | 94.7% (91.5% to 96.7%) | 95.7% (92.7% to 97.5%) | no |
| shift of both imagers (mm) | suite | 0.6 / 0.9 | 57.7% (52.0% to 63.1%) | 100.0% (98.7% to 100.0%) | yes |
| shift of both imagers (mm) | ball target | 0.9 / 1.2 | 37.3% (32.1% to 42.9%) | 98.7% (96.6% to 99.5%) | yes |
| shift of both imagers (mm) | end to end | 1.2 / 1.5 | 91.0% (87.2% to 93.7%) | 99.0% (97.1% to 99.7%) | yes |
| shift of both imagers (mm) | laser coincidence | never | at largest size: 0.0% (0.0% to 1.3%) |  |  |
| shift of both imagers (mm) | path verification | never | at largest size: 0.0% (0.0% to 1.3%) |  |  |
| shift of both imagers (mm) | delivery qa | never | at largest size: 89.7% (85.7% to 92.6%) |  |  |
| shift of both imagers (mm) | imager alignment | 0.6 / 0.9 | 52.3% (46.7% to 57.9%) | 99.0% (97.1% to 99.7%) | yes |
| tilt of one imager (mrad) | suite | 0.8 / 1 | 92.7% (89.1% to 95.1%) | 95.0% (91.9% to 96.9%) | no |
| tilt of one imager (mrad) | ball target | never | at largest size: 94.0% (90.7% to 96.2%) |  |  |
| tilt of one imager (mrad) | end to end | never | at largest size: 94.7% (91.5% to 96.7%) |  |  |
| tilt of one imager (mrad) | laser coincidence | never | at largest size: 0.0% (0.0% to 1.3%) |  |  |
| tilt of one imager (mrad) | path verification | never | at largest size: 0.0% (0.0% to 1.3%) |  |  |
| tilt of one imager (mrad) | delivery qa | never | at largest size: 45.7% (40.1% to 51.3%) |  |  |
| tilt of one imager (mrad) | imager alignment | 0.8 / 1 | 92.3% (88.8% to 94.8%) | 95.0% (91.9% to 96.9%) | no |
| tilt of both imagers (mrad) | suite | 0.2 / 0.4 | 15.3% (11.7% to 19.8%) | 98.3% (96.2% to 99.3%) | yes |
| tilt of both imagers (mrad) | ball target | 1.2 / 1.4 | 91.7% (88.0% to 94.3%) | 95.0% (91.9% to 96.9%) | no |
| tilt of both imagers (mrad) | end to end | 1.2 / 1.4 | 91.7% (88.0% to 94.3%) | 95.0% (91.9% to 96.9%) | no |
| tilt of both imagers (mrad) | laser coincidence | never | at largest size: 0.0% (0.0% to 1.3%) |  |  |
| tilt of both imagers (mrad) | path verification | never | at largest size: 0.0% (0.0% to 1.3%) |  |  |
| tilt of both imagers (mrad) | delivery qa | never | at largest size: 70.0% (64.6% to 74.9%) |  |  |
| tilt of both imagers (mrad) | imager alignment | 0.2 / 0.4 | 13.7% (10.2% to 18.0%) | 98.0% (95.7% to 99.1%) | yes |
| registration noise (mm) | suite | 1.6 / 1.8 | 93.3% (89.9% to 95.6%) | 95.3% (92.3% to 97.2%) | no |
| registration noise (mm) | ball target | 1.6 / 1.8 | 93.0% (89.5% to 95.4%) | 95.0% (91.9% to 96.9%) | no |
| registration noise (mm) | end to end | never | at largest size: 3.7% (2.1% to 6.4%) |  |  |
| registration noise (mm) | laser coincidence | never | at largest size: 0.0% (0.0% to 1.3%) |  |  |
| registration noise (mm) | path verification | never | at largest size: 0.0% (0.0% to 1.3%) |  |  |
| registration noise (mm) | delivery qa | never | at largest size: 0.0% (0.0% to 1.3%) |  |  |
| registration noise (mm) | imager alignment | never | at largest size: 0.0% (0.0% to 1.3%) |  |  |
| registration bias (mm) | suite | 1 / 1.2 | 91.0% (87.2% to 93.7%) | 100.0% (98.7% to 100.0%) | yes |
| registration bias (mm) | ball target | 1 / 1.2 | 69.3% (63.9% to 74.3%) | 99.0% (97.1% to 99.7%) | yes |
| registration bias (mm) | end to end | 1.2 / 1.4 | 92.0% (88.4% to 94.6%) | 99.0% (97.1% to 99.7%) | yes |
| registration bias (mm) | laser coincidence | never | at largest size: 0.0% (0.0% to 1.3%) |  |  |
| registration bias (mm) | path verification | never | at largest size: 0.0% (0.0% to 1.3%) |  |  |
| registration bias (mm) | delivery qa | never | at largest size: 3.3% (1.8% to 6.0%) |  |  |
| registration bias (mm) | imager alignment | never | at largest size: 0.0% (0.0% to 1.3%) |  |  |
