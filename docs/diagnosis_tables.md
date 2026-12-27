# Diagnosis tables

Written by `scripts/run_diagnosis_details.py`; do not edit by hand.
Shares are percentages with 95 % Wilson intervals.

## Learned diagnosers refitted, and noise modes, on the 9,000 test surveys

| Survey | Diagnoser | Exact | Top two | ECE |
|---|---|---|---|---|
| Standard | Model-based, noise fixed at nominal | 88.2 [87.5, 88.9] | 98.8 [98.6, 99.0] | 0.026 |
| Standard | Model-based, noise estimated | 88.2 [87.5, 88.9] | 98.8 [98.6, 99.0] | 0.026 |
| Standard | Network | 83.4 [82.6, 84.2] | 97.3 [97.0, 97.6] | 0.035 |
| Standard | Trees | 82.7 [81.9, 83.5] | 96.2 [95.8, 96.6] | 0.049 |
| Extended | Model-based, noise fixed at nominal | 96.5 [96.1, 96.9] | 99.5 [99.3, 99.6] | 0.006 |
| Extended | Model-based, noise estimated | 96.5 [96.1, 96.9] | 99.5 [99.3, 99.6] | 0.006 |
| Extended | Network | 91.4 [90.8, 92.0] | 98.4 [98.1, 98.6] | 0.030 |
| Standard | Model-based, finer grid, tried after the test | 89.5 [88.9, 90.1] | 99.0 [98.8, 99.2] | 0.003 |
| Extended | Model-based, finer grid, tried after the test | 96.9 [96.5, 97.2] | 99.6 [99.4, 99.7] | 0.002 |

## Exact accuracy by survey noise (3,600 separate surveys per level)

The nominal noise is 0.10 mm.

| Noise (mm) | Network | Trees | Model-based, fixed at 0.10 mm | Model-based, estimated |
|---|---|---|---|---|
| 0.05 | 83.9 | 83.9 | 88.7 | 88.5 |
| 0.10 | 83.1 | 82.9 | 87.6 | 87.6 |
| 0.20 | 81.8 | 80.2 | 83.1 | 88.2 |
| 0.26 | 79.8 | 73.6 | 45.1 | 87.7 |
| 0.40 | 74.7 | 37.2 | 10.8 | 88.1 |

## Accuracy without the two pairs of identical marks

| Diagnoser | Other 14 classes (7,000 surveys) | Each pair as one class |
|---|---|---|
| Model-based | 96.6 [96.2, 97.0] | 96.5 [96.1, 96.8] |
| Network | 91.2 [90.5, 91.8] | 91.7 [91.2, 92.3] |
| Trees | 90.2 [89.5, 90.9] | 91.1 [90.5, 91.6] |

## Two faults at once: all pairs

`Names one`: the top answer is one of the two faults. `Names both`: the top
two answers are the two faults. `Merged` counts tool offset and tool tilt as
one fault, and likewise shift of both imagers and registration bias, because
their marks are identical; `strict` asks for the exact names.

| Diagnoser | n | Flagged faulty | Names one, merged | Names both, merged | Names one, strict | Names both, strict |
|---|---|---|---|---|---|---|
| Model-based | 4080 | 99.9 [99.8, 100.0] | 77.9 [76.6, 79.2] | 7.3 [6.5, 8.1] | 75.0 [73.6, 76.3] | 6.5 [5.8, 7.3] |
| Network | 4080 | 99.9 [99.8, 100.0] | 79.4 [78.2, 80.6] | 12.5 [11.5, 13.5] | 74.2 [72.9, 75.5] | 10.2 [9.4, 11.2] |
| Trees | 4080 | 100.0 [99.8, 100.0] | 80.8 [79.5, 81.9] | 28.5 [27.1, 29.9] | 78.3 [77.0, 79.6] | 23.3 [22.0, 24.6] |

## Two faults at once: pair by pair

Counts out of n surveys, merged rule, in the order model-based / network /
trees. With n = 30 a count of 15 has an interval of about 33 to 67 %, so
single rows are indicative only.

| Fault 1 | Fault 2 | n | Flagged faulty | Names one | Names both |
|---|---|---|---|---|---|
| encoder_offset_joint_1 | encoder_offset_joint_2 | 30 | 30 / 30 / 30 | 0 / 10 / 0 | 0 / 0 / 0 |
| encoder_offset_joint_1 | encoder_offset_joint_3 | 30 | 30 / 30 / 30 | 1 / 7 / 0 | 0 / 0 / 0 |
| encoder_offset_joint_1 | encoder_offset_joint_4 | 30 | 30 / 30 / 30 | 1 / 13 / 3 | 0 / 0 / 0 |
| encoder_offset_joint_1 | encoder_offset_joint_5 | 30 | 30 / 30 / 30 | 1 / 10 / 10 | 0 / 0 / 0 |
| encoder_offset_joint_1 | encoder_offset_joint_6 | 30 | 30 / 30 / 30 | 1 / 11 / 1 | 0 / 0 / 0 |
| encoder_offset_joint_1 | thermal_expansion | 30 | 30 / 30 / 30 | 8 / 17 / 14 | 0 / 0 / 0 |
| encoder_offset_joint_1 | link_length | 30 | 30 / 30 / 30 | 0 / 3 / 4 | 0 / 0 / 0 |
| encoder_offset_joint_1 | tool_offset | 30 | 30 / 30 / 30 | 30 / 30 / 29 | 2 / 7 / 3 |
| encoder_offset_joint_1 | tool_tilt | 30 | 30 / 30 / 30 | 30 / 30 / 30 | 3 / 6 / 5 |
| encoder_offset_joint_1 | stale_calibration | 30 | 30 / 30 / 30 | 30 / 30 / 30 | 8 / 14 / 10 |
| encoder_offset_joint_1 | imager_shift_one | 30 | 30 / 30 / 30 | 29 / 28 / 30 | 1 / 3 / 2 |
| encoder_offset_joint_1 | imager_shift_both | 30 | 30 / 30 / 30 | 29 / 28 / 30 | 0 / 2 / 7 |
| encoder_offset_joint_1 | imager_tilt_one | 30 | 30 / 30 / 30 | 28 / 19 / 30 | 1 / 0 / 10 |
| encoder_offset_joint_1 | imager_tilt_both | 30 | 30 / 30 / 30 | 29 / 27 / 30 | 5 / 5 / 29 |
| encoder_offset_joint_1 | registration_noise | 30 | 30 / 30 / 30 | 30 / 29 / 30 | 0 / 6 / 20 |
| encoder_offset_joint_1 | registration_bias | 30 | 30 / 30 / 30 | 30 / 30 / 30 | 1 / 2 / 11 |
| encoder_offset_joint_2 | encoder_offset_joint_3 | 30 | 30 / 30 / 30 | 2 / 10 / 10 | 0 / 0 / 0 |
| encoder_offset_joint_2 | encoder_offset_joint_4 | 30 | 30 / 30 / 30 | 0 / 10 / 9 | 0 / 0 / 0 |
| encoder_offset_joint_2 | encoder_offset_joint_5 | 30 | 30 / 30 / 30 | 2 / 18 / 10 | 0 / 0 / 0 |
| encoder_offset_joint_2 | encoder_offset_joint_6 | 30 | 30 / 30 / 30 | 1 / 9 / 11 | 0 / 0 / 0 |
| encoder_offset_joint_2 | thermal_expansion | 30 | 30 / 30 / 30 | 7 / 9 / 20 | 0 / 0 / 0 |
| encoder_offset_joint_2 | link_length | 30 | 30 / 30 / 30 | 1 / 24 / 17 | 0 / 9 / 3 |
| encoder_offset_joint_2 | tool_offset | 30 | 30 / 30 / 30 | 30 / 30 / 30 | 3 / 2 / 7 |
| encoder_offset_joint_2 | tool_tilt | 30 | 30 / 30 / 30 | 30 / 30 / 30 | 0 / 7 / 6 |
| encoder_offset_joint_2 | stale_calibration | 30 | 30 / 30 / 30 | 30 / 29 / 30 | 4 / 4 / 8 |
| encoder_offset_joint_2 | imager_shift_one | 30 | 30 / 30 / 30 | 29 / 22 / 30 | 0 / 1 / 5 |
| encoder_offset_joint_2 | imager_shift_both | 30 | 30 / 30 / 30 | 30 / 28 / 30 | 2 / 3 / 12 |
| encoder_offset_joint_2 | imager_tilt_one | 30 | 30 / 30 / 30 | 28 / 23 / 30 | 0 / 2 / 12 |
| encoder_offset_joint_2 | imager_tilt_both | 30 | 30 / 30 / 30 | 28 / 24 / 30 | 4 / 5 / 7 |
| encoder_offset_joint_2 | registration_noise | 30 | 30 / 30 / 30 | 30 / 29 / 30 | 1 / 4 / 20 |
| encoder_offset_joint_2 | registration_bias | 30 | 30 / 30 / 30 | 30 / 26 / 30 | 1 / 0 / 6 |
| encoder_offset_joint_3 | encoder_offset_joint_4 | 30 | 30 / 30 / 30 | 1 / 9 / 19 | 0 / 0 / 0 |
| encoder_offset_joint_3 | encoder_offset_joint_5 | 30 | 30 / 30 / 30 | 1 / 12 / 3 | 0 / 0 / 0 |
| encoder_offset_joint_3 | encoder_offset_joint_6 | 30 | 30 / 30 / 30 | 2 / 11 / 12 | 0 / 0 / 0 |
| encoder_offset_joint_3 | thermal_expansion | 30 | 30 / 30 / 30 | 3 / 27 / 30 | 0 / 2 / 9 |
| encoder_offset_joint_3 | link_length | 30 | 30 / 30 / 30 | 1 / 20 / 15 | 0 / 3 / 3 |
| encoder_offset_joint_3 | tool_offset | 30 | 30 / 30 / 30 | 30 / 30 / 30 | 2 / 0 / 7 |
| encoder_offset_joint_3 | tool_tilt | 30 | 30 / 30 / 30 | 30 / 30 / 30 | 0 / 4 / 8 |
| encoder_offset_joint_3 | stale_calibration | 30 | 30 / 30 / 30 | 30 / 30 / 30 | 11 / 15 / 11 |
| encoder_offset_joint_3 | imager_shift_one | 30 | 30 / 30 / 30 | 30 / 23 / 30 | 0 / 0 / 3 |
| encoder_offset_joint_3 | imager_shift_both | 30 | 30 / 30 / 30 | 30 / 30 / 30 | 1 / 13 / 20 |
| encoder_offset_joint_3 | imager_tilt_one | 30 | 30 / 30 / 30 | 29 / 25 / 30 | 1 / 3 / 12 |
| encoder_offset_joint_3 | imager_tilt_both | 30 | 30 / 30 / 30 | 30 / 26 / 30 | 6 / 3 / 25 |
| encoder_offset_joint_3 | registration_noise | 30 | 30 / 30 / 30 | 30 / 26 / 30 | 1 / 1 / 26 |
| encoder_offset_joint_3 | registration_bias | 30 | 30 / 30 / 30 | 29 / 30 / 30 | 2 / 9 / 14 |
| encoder_offset_joint_4 | encoder_offset_joint_5 | 30 | 30 / 30 / 30 | 1 / 11 / 2 | 0 / 0 / 0 |
| encoder_offset_joint_4 | encoder_offset_joint_6 | 30 | 30 / 30 / 30 | 0 / 15 / 7 | 0 / 0 / 0 |
| encoder_offset_joint_4 | thermal_expansion | 30 | 30 / 30 / 30 | 8 / 18 / 27 | 0 / 0 / 0 |
| encoder_offset_joint_4 | link_length | 30 | 30 / 30 / 30 | 0 / 14 / 14 | 0 / 0 / 0 |
| encoder_offset_joint_4 | tool_offset | 30 | 30 / 30 / 30 | 30 / 30 / 30 | 0 / 2 / 10 |
| encoder_offset_joint_4 | tool_tilt | 30 | 30 / 30 / 30 | 30 / 30 / 30 | 2 / 4 / 4 |
| encoder_offset_joint_4 | stale_calibration | 30 | 30 / 30 / 30 | 30 / 29 / 30 | 7 / 12 / 13 |
| encoder_offset_joint_4 | imager_shift_one | 30 | 30 / 30 / 30 | 28 / 21 / 30 | 2 / 1 / 2 |
| encoder_offset_joint_4 | imager_shift_both | 30 | 30 / 30 / 30 | 30 / 27 / 30 | 1 / 2 / 11 |
| encoder_offset_joint_4 | imager_tilt_one | 30 | 30 / 30 / 30 | 29 / 22 / 30 | 2 / 1 / 15 |
| encoder_offset_joint_4 | imager_tilt_both | 30 | 30 / 30 / 30 | 30 / 26 / 30 | 5 / 2 / 24 |
| encoder_offset_joint_4 | registration_noise | 30 | 30 / 30 / 30 | 30 / 30 / 30 | 1 / 2 / 22 |
| encoder_offset_joint_4 | registration_bias | 30 | 30 / 30 / 30 | 29 / 29 / 30 | 1 / 2 / 6 |
| encoder_offset_joint_5 | encoder_offset_joint_6 | 30 | 30 / 30 / 30 | 1 / 9 / 0 | 0 / 0 / 0 |
| encoder_offset_joint_5 | thermal_expansion | 30 | 30 / 30 / 30 | 7 / 24 / 17 | 0 / 0 / 0 |
| encoder_offset_joint_5 | link_length | 30 | 30 / 30 / 30 | 2 / 14 / 8 | 0 / 0 / 0 |
| encoder_offset_joint_5 | tool_offset | 30 | 30 / 30 / 30 | 30 / 30 / 30 | 1 / 7 / 5 |
| encoder_offset_joint_5 | tool_tilt | 30 | 30 / 30 / 30 | 30 / 30 / 30 | 0 / 4 / 4 |
| encoder_offset_joint_5 | stale_calibration | 30 | 30 / 30 / 30 | 30 / 29 / 30 | 6 / 14 / 12 |
| encoder_offset_joint_5 | imager_shift_one | 30 | 30 / 30 / 30 | 30 / 20 / 30 | 2 / 2 / 9 |
| encoder_offset_joint_5 | imager_shift_both | 30 | 30 / 30 / 30 | 30 / 21 / 30 | 1 / 0 / 12 |
| encoder_offset_joint_5 | imager_tilt_one | 30 | 30 / 30 / 30 | 28 / 25 / 30 | 0 / 7 / 9 |
| encoder_offset_joint_5 | imager_tilt_both | 30 | 30 / 30 / 30 | 29 / 23 / 30 | 5 / 1 / 25 |
| encoder_offset_joint_5 | registration_noise | 30 | 30 / 30 / 30 | 30 / 30 / 30 | 0 / 3 / 24 |
| encoder_offset_joint_5 | registration_bias | 30 | 30 / 30 / 30 | 30 / 25 / 30 | 1 / 0 / 8 |
| encoder_offset_joint_6 | thermal_expansion | 30 | 30 / 30 / 30 | 6 / 17 / 25 | 0 / 0 / 1 |
| encoder_offset_joint_6 | link_length | 30 | 30 / 30 / 30 | 2 / 16 / 17 | 0 / 0 / 0 |
| encoder_offset_joint_6 | tool_offset | 30 | 30 / 30 / 30 | 30 / 30 / 30 | 2 / 5 / 12 |
| encoder_offset_joint_6 | tool_tilt | 30 | 30 / 30 / 30 | 30 / 30 / 30 | 0 / 7 / 14 |
| encoder_offset_joint_6 | stale_calibration | 30 | 30 / 30 / 30 | 30 / 30 / 30 | 7 / 10 / 11 |
| encoder_offset_joint_6 | imager_shift_one | 30 | 30 / 30 / 30 | 30 / 25 / 30 | 1 / 0 / 7 |
| encoder_offset_joint_6 | imager_shift_both | 30 | 30 / 30 / 30 | 30 / 29 / 30 | 0 / 0 / 15 |
| encoder_offset_joint_6 | imager_tilt_one | 30 | 30 / 30 / 30 | 27 / 27 / 29 | 2 / 1 / 11 |
| encoder_offset_joint_6 | imager_tilt_both | 30 | 30 / 30 / 30 | 30 / 24 / 30 | 4 / 1 / 18 |
| encoder_offset_joint_6 | registration_noise | 30 | 30 / 30 / 30 | 30 / 28 / 30 | 2 / 1 / 26 |
| encoder_offset_joint_6 | registration_bias | 30 | 30 / 30 / 30 | 30 / 29 / 30 | 0 / 1 / 12 |
| thermal_expansion | link_length | 30 | 30 / 30 / 30 | 8 / 23 / 23 | 0 / 5 / 1 |
| thermal_expansion | tool_offset | 30 | 30 / 30 / 30 | 30 / 30 / 29 | 4 / 5 / 7 |
| thermal_expansion | tool_tilt | 30 | 30 / 30 / 30 | 30 / 30 / 30 | 2 / 11 / 10 |
| thermal_expansion | stale_calibration | 30 | 30 / 30 / 30 | 30 / 30 / 30 | 2 / 3 / 0 |
| thermal_expansion | imager_shift_one | 30 | 30 / 30 / 30 | 28 / 23 / 15 | 3 / 5 / 5 |
| thermal_expansion | imager_shift_both | 30 | 30 / 30 / 30 | 30 / 29 / 27 | 1 / 4 / 9 |
| thermal_expansion | imager_tilt_one | 30 | 30 / 30 / 30 | 28 / 16 / 26 | 0 / 1 / 10 |
| thermal_expansion | imager_tilt_both | 30 | 30 / 30 / 30 | 30 / 30 / 29 | 0 / 5 / 13 |
| thermal_expansion | registration_noise | 30 | 30 / 30 / 30 | 30 / 29 / 30 | 0 / 6 / 26 |
| thermal_expansion | registration_bias | 30 | 30 / 30 / 30 | 30 / 30 / 30 | 2 / 4 / 15 |
| link_length | tool_offset | 30 | 30 / 30 / 30 | 30 / 30 / 30 | 0 / 4 / 10 |
| link_length | tool_tilt | 30 | 30 / 30 / 30 | 30 / 30 / 30 | 0 / 2 / 8 |
| link_length | stale_calibration | 30 | 30 / 30 / 30 | 30 / 30 / 30 | 11 / 18 / 16 |
| link_length | imager_shift_one | 30 | 30 / 30 / 30 | 29 / 26 / 29 | 0 / 0 / 5 |
| link_length | imager_shift_both | 30 | 30 / 30 / 30 | 30 / 29 / 30 | 4 / 1 / 10 |
| link_length | imager_tilt_one | 30 | 30 / 30 / 30 | 30 / 24 / 25 | 2 / 2 / 11 |
| link_length | imager_tilt_both | 30 | 30 / 30 / 30 | 30 / 27 / 30 | 1 / 3 / 23 |
| link_length | registration_noise | 30 | 30 / 30 / 30 | 30 / 30 / 29 | 0 / 5 / 24 |
| link_length | registration_bias | 30 | 30 / 30 / 30 | 30 / 30 / 30 | 1 / 0 / 10 |
| tool_offset | tool_tilt | 30 | 28 / 28 / 28 | 28 / 28 / 28 | 27 / 28 / 23 |
| tool_offset | stale_calibration | 30 | 30 / 30 / 30 | 30 / 30 / 30 | 3 / 5 / 2 |
| tool_offset | imager_shift_one | 30 | 30 / 30 / 30 | 26 / 20 / 9 | 0 / 1 / 0 |
| tool_offset | imager_shift_both | 30 | 30 / 30 / 30 | 29 / 30 / 30 | 0 / 3 / 8 |
| tool_offset | imager_tilt_one | 30 | 30 / 30 / 30 | 26 / 25 / 22 | 0 / 1 / 0 |
| tool_offset | imager_tilt_both | 30 | 30 / 30 / 30 | 26 / 23 / 9 | 0 / 1 / 0 |
| tool_offset | registration_noise | 30 | 30 / 30 / 30 | 30 / 30 / 30 | 0 / 8 / 13 |
| tool_offset | registration_bias | 30 | 30 / 30 / 30 | 29 / 30 / 30 | 0 / 3 / 15 |
| tool_tilt | stale_calibration | 30 | 30 / 30 / 30 | 30 / 28 / 28 | 1 / 3 / 6 |
| tool_tilt | imager_shift_one | 30 | 30 / 30 / 30 | 25 / 17 / 11 | 1 / 1 / 0 |
| tool_tilt | imager_shift_both | 30 | 30 / 30 / 30 | 27 / 30 / 29 | 0 / 1 / 8 |
| tool_tilt | imager_tilt_one | 30 | 30 / 30 / 30 | 26 / 18 / 22 | 0 / 0 / 0 |
| tool_tilt | imager_tilt_both | 30 | 30 / 30 / 30 | 30 / 22 / 15 | 0 / 0 / 0 |
| tool_tilt | registration_noise | 30 | 30 / 30 / 30 | 30 / 30 / 29 | 0 / 8 / 15 |
| tool_tilt | registration_bias | 30 | 30 / 30 / 30 | 28 / 29 / 30 | 0 / 3 / 9 |
| stale_calibration | imager_shift_one | 30 | 30 / 30 / 30 | 30 / 28 / 29 | 3 / 4 / 3 |
| stale_calibration | imager_shift_both | 30 | 30 / 30 / 30 | 30 / 28 / 30 | 6 / 5 / 9 |
| stale_calibration | imager_tilt_one | 30 | 30 / 30 / 30 | 29 / 27 / 28 | 3 / 9 / 14 |
| stale_calibration | imager_tilt_both | 30 | 30 / 30 / 30 | 30 / 30 / 30 | 5 / 7 / 17 |
| stale_calibration | registration_noise | 30 | 30 / 30 / 30 | 30 / 30 / 30 | 2 / 13 / 23 |
| stale_calibration | registration_bias | 30 | 30 / 30 / 30 | 30 / 27 / 29 | 5 / 2 / 3 |
| imager_shift_one | imager_shift_both | 30 | 30 / 30 / 30 | 18 / 12 / 13 | 1 / 1 / 3 |
| imager_shift_one | imager_tilt_one | 30 | 30 / 30 / 30 | 19 / 18 / 25 | 18 / 18 / 23 |
| imager_shift_one | imager_tilt_both | 30 | 30 / 30 / 30 | 26 / 20 / 23 | 6 / 2 / 4 |
| imager_shift_one | registration_noise | 30 | 30 / 30 / 30 | 30 / 17 / 11 | 0 / 3 / 0 |
| imager_shift_one | registration_bias | 30 | 30 / 30 / 30 | 21 / 18 / 14 | 1 / 1 / 0 |
| imager_shift_both | imager_tilt_one | 30 | 30 / 30 / 30 | 19 / 18 / 22 | 3 / 1 / 1 |
| imager_shift_both | imager_tilt_both | 30 | 30 / 30 / 30 | 26 / 20 / 13 | 11 / 8 / 2 |
| imager_shift_both | registration_noise | 30 | 30 / 30 / 30 | 30 / 24 / 29 | 1 / 0 / 22 |
| imager_shift_both | registration_bias | 30 | 30 / 30 / 30 | 28 / 28 / 30 | 21 / 26 / 19 |
| imager_tilt_one | imager_tilt_both | 30 | 30 / 30 / 30 | 25 / 24 / 27 | 14 / 15 / 18 |
| imager_tilt_one | registration_noise | 30 | 30 / 30 / 30 | 30 / 21 / 23 | 0 / 3 / 0 |
| imager_tilt_one | registration_bias | 30 | 29 / 29 / 30 | 20 / 18 / 18 | 0 / 1 / 0 |
| imager_tilt_both | registration_noise | 30 | 30 / 30 / 30 | 30 / 28 / 16 | 2 / 1 / 0 |
| imager_tilt_both | registration_bias | 30 | 30 / 30 / 30 | 27 / 25 / 18 | 14 / 11 / 1 |
| registration_noise | registration_bias | 30 | 30 / 30 / 30 | 30 / 25 / 30 | 0 / 1 / 24 |
