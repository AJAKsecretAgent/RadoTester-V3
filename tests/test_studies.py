"""The studies: raw readings, their judgement and the model-based diagnoser."""

from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from radotester.coverage.analysis import load_coverage_study
from radotester.coverage.detection import CoverageStudy, draw_trial
from radotester.coverage.dosimetry import isodose_threshold
from radotester.diagnose.dataset import DataSource, data_source, generate_set
from radotester.diagnose.settings import DiagnosisSettings, load_diagnosis_settings
from radotester.diagnose.survey import exact_survey, survey_features
from radotester.errors.faults import apply
from radotester.errors.state import MachineState
from radotester.imaging.registration import fit_rigid_transforms
from radotester.montecarlo.budget import scaled_budget
from radotester.montecarlo.parallel import RunSettings
from radotester.qa.result import QATest
from radotester.simulation import Simulator, planned_target_pose, simulate_e2e
from radotester.studies.config import load_studies_config
from radotester.studies.identifiability import (
    observability,
    principal_angles_rad,
    unmatched_shares,
)
from radotester.studies.physics import (
    PARAMETER_COUNT,
    PLAIN,
    Grids,
    PhysicsDiagnoser,
    SurveyDesign,
    block_slice,
    class_probabilities,
    evidence_at_unknown_noise,
    extra_readings,
    far_miss_mm,
    log_evidence,
    physics_diagnoser,
    state_of_parameters,
    survey_jacobian,
    zero_noise,
)
from radotester.studies.readings import (
    FIRST_GAMMA_COLUMN,
    Reading,
    ReadingsStudy,
    draw_readings_trial,
    readings_table,
    single_fault_conditions,
    trial_readings,
)
from radotester.studies.suite import (
    TESTS,
    Limits,
    end_to_end_mm,
    exposure_days,
    failures,
    scores,
    separation,
)
from radotester.studies.surveys import DesignedSource, designed_surveys

SERIAL = RunSettings(1, 1)


@pytest.fixture(scope="module")
def coverage(simulator: Simulator, config_dir: Path) -> CoverageStudy:
    return load_coverage_study(simulator, config_dir)


@pytest.fixture(scope="module")
def study(
    simulator: Simulator, coverage: CoverageStudy, config_dir: Path
) -> ReadingsStudy:
    config = load_studies_config(config_dir / "studies.yaml")
    return ReadingsStudy(
        program=coverage.program,
        budget=coverage.budget,
        faults=coverage.faults,
        conditions=((), ((0, 2.0),), ((0, 2.0), (9, 2.0))),
        gammas=config.gammas(coverage.program.config.delivery_qa.gamma)[:2],
        planning_sigma_mm=0.0,
        coverage_threshold=isodose_threshold(simulator),
        root_seed=3,
    )


@pytest.fixture(scope="module")
def limits(config_dir: Path) -> Limits:
    return load_studies_config(config_dir / "studies.yaml").limits()[0]


def test_shipped_limits_are_those_of_the_tolerance_file(
    limits: Limits, coverage: CoverageStudy
) -> None:
    qa = coverage.program.config
    assert limits.ball_target_mm == qa.ball_target.tolerance_mm
    assert limits.end_to_end_mm == qa.end_to_end.tolerance_mm
    assert limits.laser_mm == qa.laser_coincidence.acceptable_mm
    assert limits.path_node_mm == qa.path_verification.node_mm
    assert limits.path_rms_mm == qa.path_verification.acceptable_rms_mm
    assert limits.alignment_px == qa.imager_alignment.tolerance_px
    assert limits.gamma_pass_percent == qa.delivery_qa.pass_percent
    assert limits.gamma_column == 0


def test_chain_errors_add_up_to_the_fitted_total(config_dir: Path) -> None:
    chain = load_studies_config(config_dir / "studies.yaml").measurement_chain
    total_mm = np.hypot(chain.planning_sigma_mm, chain.film_sigma_mm)
    assert total_mm == pytest.approx(0.22, abs=0.001)


def test_single_fault_conditions_start_sound_and_end_at_the_largest_size(
    coverage: CoverageStudy,
) -> None:
    conditions = single_fault_conditions(coverage.faults, 4)
    assert conditions[0] == ()
    assert len(conditions) == 1 + 4 * len(coverage.faults)
    assert conditions[4] == ((0, coverage.faults[0].max_magnitude),)
    assert conditions[1][0][1] == pytest.approx(coverage.faults[0].max_magnitude / 4)


def test_trial_is_the_machine_and_noise_of_the_coverage_analysis(
    study: ReadingsStudy, coverage: CoverageStudy
) -> None:
    same_seed = replace(coverage, root_seed=study.root_seed)
    trial = draw_readings_trial(study, 5)
    expected = draw_trial(same_seed, 5)
    np.testing.assert_array_equal(
        trial.background.arm.encoder_offset_rad,
        expected.background.arm.encoder_offset_rad,
    )
    np.testing.assert_array_equal(
        trial.noise.delivery.detector, expected.noise.delivery.detector
    )
    np.testing.assert_array_equal(trial.baseline_offset_mm, expected.baseline_offset_mm)


def test_planning_error_moves_the_dose_and_not_the_daily_check(
    study: ReadingsStudy,
) -> None:
    sound = replace(study, conditions=((),))
    shifted = replace(sound, planning_sigma_mm=1.0)
    plain, moved = trial_readings(sound, 0)[0], trial_readings(shifted, 0)[0]
    bias_mm = draw_readings_trial(shifted, 0).background.imaging.registration_bias_mm
    e2e = [Reading.E2E_X_MM, Reading.E2E_Y_MM, Reading.E2E_Z_MM]
    np.testing.assert_allclose(moved[e2e] - plain[e2e], bias_mm, atol=0.03)
    assert moved[Reading.BALL_TARGET_MM] == pytest.approx(
        plain[Reading.BALL_TARGET_MM], abs=1e-9
    )
    assert moved[Reading.PATH_MAX_MM] == plain[Reading.PATH_MAX_MM]


def test_readings_of_a_perfect_machine_are_those_of_the_plan(
    study: ReadingsStudy,
) -> None:
    perfect = replace(study, budget=scaled_budget(study.budget, 0.0), conditions=((),))
    row = trial_readings(perfect, 0)[0]
    lengths = [
        Reading.BALL_TARGET_MM,
        Reading.E2E_X_MM,
        Reading.E2E_Y_MM,
        Reading.E2E_Z_MM,
        Reading.LASER_MM,
        Reading.PATH_MAX_MM,
        Reading.PATH_RMS_MM,
        Reading.ALIGNMENT_PX,
    ]
    np.testing.assert_allclose(row[lengths], 0.0, atol=1e-6)
    np.testing.assert_array_equal(row[FIRST_GAMMA_COLUMN:], 100.0)


def test_end_to_end_reading_is_that_of_the_simulator(
    study: ReadingsStudy, simulator: Simulator
) -> None:
    trial = draw_readings_trial(study, 1)
    row = trial_readings(study, 1)[0]
    expected = simulate_e2e(
        simulator, trial.background, trial.noise.delivery, planned_target_pose()
    )
    e2e = [Reading.E2E_X_MM, Reading.E2E_Y_MM, Reading.E2E_Z_MM]
    np.testing.assert_allclose(row[e2e], expected.offset_mm, atol=1e-12)
    assert row[Reading.BLUR_MM] == pytest.approx(expected.penumbra_mm)


def test_a_fault_occurs_the_same_way_alone_and_in_a_pair(
    study: ReadingsStudy,
) -> None:
    table = trial_readings(study, 2)
    # Fault 0 is an arm fault and fault 9 a tool fault: the laser test sees
    # the tool alone and the path verification the arm alone.
    assert table[2, Reading.PATH_MAX_MM] == table[1, Reading.PATH_MAX_MM]
    assert table[2, Reading.LASER_MM] > table[1, Reading.LASER_MM]
    assert table[1, Reading.LASER_MM] == pytest.approx(
        table[0, Reading.LASER_MM], abs=1e-3
    )
    assert table[1, Reading.PATH_MAX_MM] > table[0, Reading.PATH_MAX_MM]


def test_table_is_the_same_for_one_and_two_workers(study: ReadingsStudy) -> None:
    small = replace(study, conditions=((), ((0, 1.0),)), gammas=())
    serial = readings_table(small, 2, SERIAL)
    parallel = readings_table(small, 2, RunSettings(2, 1))
    np.testing.assert_array_equal(serial, parallel)
    assert serial.shape == (2, 2, FIRST_GAMMA_COLUMN)


def test_condition_with_an_unknown_fault_is_rejected(study: ReadingsStudy) -> None:
    with pytest.raises(ValueError, match="condition"):
        replace(study, conditions=(((len(study.faults), 1.0),),))
    with pytest.raises(ValueError, match="condition"):
        replace(study, conditions=(((0, 0.0),),))


def _row(**readings: float) -> np.ndarray:
    row = np.zeros(FIRST_GAMMA_COLUMN + 1)
    row[FIRST_GAMMA_COLUMN] = 100.0
    for name, value in readings.items():
        row[Reading[name]] = value
    return row


def test_each_test_fails_from_its_own_limit(limits: Limits) -> None:
    table = np.array(
        [
            _row(),
            _row(BALL_TARGET_MM=limits.ball_target_mm),
            _row(E2E_X_MM=limits.end_to_end_mm),
            _row(LASER_MM=limits.laser_mm),
            _row(PATH_MAX_MM=0.5, PATH_RMS_MM=0.1),
            _row(ALIGNMENT_PX=limits.alignment_px),
        ]
    )
    table[4, FIRST_GAMMA_COLUMN] = limits.gamma_pass_percent
    failed = failures(table, limits)
    order = [
        QATest.BALL_TARGET,
        QATest.END_TO_END,
        QATest.LASER_COINCIDENCE,
        QATest.PATH_VERIFICATION,
        QATest.IMAGER_ALIGNMENT,
    ]
    assert not failed[0].any()
    for row, test in enumerate(order, start=1):
        assert failed[row, TESTS.index(test)]
    assert failed[4, TESTS.index(QATest.DELIVERY_QA)]
    assert failed[[1, 2, 3, 5]].sum() == 4


def test_reading_just_below_a_limit_passes_and_an_unreadable_one_fails(
    limits: Limits,
) -> None:
    below = _row(BALL_TARGET_MM=np.nextafter(limits.ball_target_mm, 0.0))
    unreadable = _row(BALL_TARGET_MM=np.nan)
    failed = failures(np.array([below, unreadable]), limits)
    assert not failed[0].any()
    assert failed[1, TESTS.index(QATest.BALL_TARGET)]


def test_film_reading_error_is_added_to_the_offset_before_its_length(
    limits: Limits,
) -> None:
    row = _row(E2E_X_MM=0.3, FILM_DRAW_X=2.0, FILM_DRAW_Y=-1.0)
    wide = replace(limits, film_sigma_mm=0.2)
    assert end_to_end_mm(row, 0.2) == pytest.approx(np.hypot(0.7, 0.2))
    assert scores(row, wide)[TESTS.index(QATest.END_TO_END)] == pytest.approx(
        np.hypot(0.7, 0.2) / limits.end_to_end_mm
    )


def test_path_limits_that_are_absent_are_not_applied(limits: Limits) -> None:
    row = _row(PATH_MAX_MM=0.6, PATH_RMS_MM=0.2, PATH_MEAN_MM=0.2)
    by_rms = replace(limits, path_node_mm=None)
    path = TESTS.index(QATest.PATH_VERIFICATION)
    assert failures(row, limits)[path]
    assert not failures(row, by_rms)[path]


def test_separation_is_a_half_for_equal_scores_and_one_for_split_ones() -> None:
    sound = np.array([0.1, 0.2, 0.3, 0.4])
    assert separation(sound, sound) == pytest.approx(0.5)
    assert separation(sound + 1.0, sound) == 1.0
    assert separation(sound - 1.0, sound) == 0.0
    assert separation(np.array([np.nan, 0.05]), sound) == pytest.approx(0.5)


def test_exposure_is_half_the_interval_of_the_most_frequent_failing_test() -> None:
    intervals = np.array([1.0, 30.0, 365.0])
    failed = np.array([[False, True, True], [True, False, True], [False, False, False]])
    np.testing.assert_array_equal(exposure_days(failed, intervals), [15.0, 0.5, np.inf])


@pytest.fixture(scope="module")
def settings(config_dir: Path) -> DiagnosisSettings:
    return load_diagnosis_settings(config_dir)


@pytest.fixture(scope="module")
def source(simulator: Simulator, settings: DiagnosisSettings) -> DataSource:
    return data_source(simulator, settings)


@pytest.fixture(scope="module")
def jacobian(simulator: Simulator) -> np.ndarray:
    return survey_jacobian(simulator)


@pytest.fixture(scope="module")
def diagnoser(source: DataSource, settings: DiagnosisSettings) -> PhysicsDiagnoser:
    return physics_diagnoser(
        source, settings.faults, Grids(6, 12, 40), 300, np.random.default_rng(0)
    )


def test_parameters_fill_the_machine_state_block_by_block() -> None:
    parameters = np.arange(1.0, PARAMETER_COUNT + 1.0)
    state = state_of_parameters(parameters)
    np.testing.assert_array_equal(
        state.arm.encoder_offset_rad, parameters[block_slice("encoder")]
    )
    np.testing.assert_array_equal(
        state.arm.tool_tilt_rad, parameters[block_slice("tool_tilt")]
    )
    np.testing.assert_array_equal(
        state.imaging.camera_translation_mm[1],
        parameters[block_slice("camera_shift")][3:],
    )
    np.testing.assert_array_equal(
        state.imaging.registration_bias_mm, parameters[block_slice("registration_bias")]
    )
    assert state.imaging.pixel_noise_px == 0.0


def test_survey_is_linear_in_the_parameters_over_the_range_of_the_faults(
    simulator: Simulator, jacobian: np.ndarray
) -> None:
    rng = np.random.default_rng(1)
    parameters = np.zeros(PARAMETER_COUNT)
    parameters[block_slice("encoder")] = 1e-3 * rng.standard_normal(6)
    parameters[block_slice("tool_offset")] = rng.standard_normal(3)
    parameters[block_slice("camera_shift")] = rng.standard_normal(6)
    parameters[block_slice("camera_tilt")] = 1e-3 * rng.standard_normal(6)
    survey = survey_features(
        exact_survey(
            simulator.room, state_of_parameters(parameters), zero_noise(simulator)
        )
    )
    predicted = jacobian @ parameters
    assert np.abs(survey).max() > 1.0
    np.testing.assert_allclose(survey, predicted, atol=0.02)


def test_jacobian_columns_show_what_each_measurement_cannot_see(
    simulator: Simulator, jacobian: np.ndarray, source: DataSource
) -> None:
    layout = source.layout
    nodes = np.arange(len(simulator.room.nodes))
    laser = layout.node_columns(nodes).reshape(len(nodes), 4)[:, 2:].ravel()
    gaps = np.arange(layout.size - 4, layout.size)
    tool = np.r_[block_slice("tool_offset"), block_slice("tool_tilt")]
    arm = block_slice("encoder")
    bias = block_slice("registration_bias")
    assert np.abs(jacobian[np.ix_(laser, tool)]).max() == pytest.approx(0.0, abs=1e-9)
    assert np.abs(jacobian[gaps][:, arm]).max() == pytest.approx(0.0, abs=1e-9)
    assert np.abs(jacobian[gaps][:, bias]).max() == pytest.approx(0.0, abs=1e-9)
    assert np.abs(jacobian[gaps][:, block_slice("camera_shift")]).max() > 0.1
    # The source position along the beam moves nothing across it.
    along = block_slice("tool_offset").start + 2
    assert np.abs(jacobian[:, along]).max() == pytest.approx(0.0, abs=1e-9)


def test_probabilities_sum_to_one_and_name_a_clear_fault(
    simulator: Simulator, source: DataSource, diagnoser: PhysicsDiagnoser
) -> None:
    rng = np.random.default_rng(2)
    nominal = MachineState.nominal(2)
    keys = source.class_keys
    rows, expected = [np.zeros(source.layout.size)], [0]
    for key in ("encoder_offset_joint_3", "thermal_expansion", "imager_tilt_both"):
        place = keys.index(key)
        fault = source.faults[place - 1]
        state = apply(fault, nominal, 0.8 * fault.max_magnitude, rng)
        rows.append(
            survey_features(exact_survey(simulator.room, state, zero_noise(simulator)))
        )
        expected.append(place)
    probabilities = class_probabilities(diagnoser, np.array(rows))
    np.testing.assert_allclose(probabilities.sum(axis=1), 1.0)
    assert probabilities.argmax(axis=1).tolist() == expected
    assert probabilities[1:].max(axis=1).min() > 0.95


def test_one_class_per_fault_of_the_catalogue_with_no_fault_first(
    source: DataSource, diagnoser: PhysicsDiagnoser
) -> None:
    assert len(diagnoser.classes) == len(source.class_keys)
    assert diagnoser.classes[0] == ()
    cameras = 2
    assert (
        len(diagnoser.classes[source.class_keys.index("imager_shift_one")]) == cameras
    )
    assert diagnoser.covariance.shape == (source.layout.size, source.layout.size)
    assert np.all(np.linalg.eigvalsh(diagnoser.covariance) > 0.0)


def test_registration_error_at_the_centroid_is_the_localisation_error_by_root_n() -> (
    None
):
    # Closed form for point-based rigid registration: at the centroid of n
    # fiducials the expected squared target error is the expected squared
    # localisation error of one fiducial divided by n.
    rng = np.random.default_rng(4)
    fiducials_mm = np.array(
        [
            [20.0, 5.0, -10.0],
            [-12.0, 18.0, -8.0],
            [-8.0, -22.0, -6.0],
            [3.0, -2.0, 20.0],
        ]
    )
    sigma_mm = 0.2
    measured = fiducials_mm + sigma_mm * rng.standard_normal((20000, 4, 3))
    fitted = fit_rigid_transforms(fiducials_mm, measured)
    centroid = np.append(fiducials_mm.mean(axis=0), 1.0)
    error_mm = (fitted @ centroid)[:, :3] - centroid[:3]
    mean_square = float(np.mean(np.sum(error_mm**2, axis=1)))
    assert mean_square == pytest.approx(3.0 * sigma_mm**2 / 4.0, rel=0.03)


EXTENDED = SurveyDesign((0, 40, 80, 120), 200.0, alignment=True)


@pytest.fixture(scope="module")
def extended(source: DataSource, settings: DiagnosisSettings) -> PhysicsDiagnoser:
    return physics_diagnoser(
        source,
        settings.faults,
        Grids(6, 12, 40),
        300,
        np.random.default_rng(0),
        EXTENDED,
    )


def _pair_angles(
    diagnoser: PhysicsDiagnoser, source: DataSource, first: str, second: str
) -> tuple[float, float]:
    keys = list(source.class_keys)
    smallest, largest = principal_angles_rad(diagnoser)
    place = keys.index(first), keys.index(second)
    return float(smallest[place]), float(largest[place])


@pytest.mark.parametrize(
    ("first", "second"),
    [("tool_offset", "tool_tilt"), ("imager_shift_both", "registration_bias")],
)
def test_node_survey_cannot_tell_the_two_confused_pairs_apart(
    diagnoser: PhysicsDiagnoser, source: DataSource, first: str, second: str
) -> None:
    # Every mark of the one fault is a mark of the other: both angles vanish.
    _, largest = _pair_angles(diagnoser, source, first, second)
    assert largest == pytest.approx(0.0, abs=1e-3)


@pytest.mark.parametrize(
    ("first", "second"),
    [("tool_offset", "tool_tilt"), ("imager_shift_both", "registration_bias")],
)
def test_extended_survey_tells_the_two_confused_pairs_apart(
    extended: PhysicsDiagnoser, source: DataSource, first: str, second: str
) -> None:
    smallest, _ = _pair_angles(extended, source, first, second)
    assert smallest > np.radians(10.0)


def test_extended_survey_sees_more_of_the_machine(
    diagnoser: PhysicsDiagnoser, extended: PhysicsDiagnoser
) -> None:
    plain, more = observability(diagnoser), observability(extended)
    assert plain.rank < more.rank <= plain.parameter_count
    assert plain.block_ranks["tool_offset"] == 2
    assert plain.block_ranks["registration_bias"] == 3


def test_far_reading_grows_with_a_tilt_and_not_with_an_offset(
    simulator: Simulator,
) -> None:
    room = simulator.room
    distance_mm = 800.0
    near = SurveyDesign((0,), 0.0, alignment=False)
    far = SurveyDesign((0,), 200.0, alignment=False)
    offset = np.zeros(PARAMETER_COUNT)
    offset[block_slice("tool_offset")] = [0.3, -0.2, 0.0]
    tilt = np.zeros(PARAMETER_COUNT)
    tilt[block_slice("tool_tilt")] = [4e-4, -3e-4]
    shifted = state_of_parameters(offset)
    tilted = state_of_parameters(tilt)
    assert far_miss_mm(room, shifted, far) == pytest.approx(
        far_miss_mm(room, shifted, near), abs=1e-4
    )
    growth = (distance_mm + 200.0) / distance_mm
    assert far_miss_mm(room, tilted, far) == pytest.approx(
        growth * far_miss_mm(room, tilted, near), abs=1e-4
    )


def test_plain_design_adds_nothing_and_extras_are_zero_on_a_perfect_machine(
    simulator: Simulator,
) -> None:
    room = simulator.room
    perfect = MachineState.nominal(len(room.imaging.cameras))
    assert extra_readings(room, perfect, PLAIN, 0.1, None).size == 0
    extras = extra_readings(room, perfect, EXTENDED, 0.1, None)
    assert extras.size == EXTENDED.extra_count(len(room.imaging.cameras))
    assert extras == pytest.approx(0.0, abs=1e-9)


def test_unmatched_share_is_zero_for_the_identical_pairs_and_large_elsewhere(
    diagnoser: PhysicsDiagnoser, source: DataSource
) -> None:
    keys = list(source.class_keys)
    shares = unmatched_shares(diagnoser)
    offset, tilt = keys.index("tool_offset"), keys.index("tool_tilt")
    encoder = keys.index("encoder_offset_joint_1")
    assert shares[offset, tilt] == pytest.approx(0.0, abs=1e-3)
    assert shares[tilt, offset] == pytest.approx(0.0, abs=1e-3)
    assert shares[encoder, offset] > 0.9
    assert np.isnan(shares[encoder, encoder])
    assert np.isnan(shares[keys.index("registration_noise")]).all()


def test_reduced_diagnoser_is_the_diagnoser_of_the_kept_columns(
    diagnoser: PhysicsDiagnoser,
) -> None:
    kept = np.array([0, 1, 2, 3, 40, 41, 42, 43, 560, 561])
    part = diagnoser.reduced(kept)
    assert part.jacobian == pytest.approx(diagnoser.jacobian[kept])
    assert part.covariance == pytest.approx(diagnoser.covariance[np.ix_(kept, kept)])
    assert part.measured_columns.tolist() == [1.0] * 8 + [0.0] * 2
    assert part.classes is diagnoser.classes


def test_a_larger_noise_widens_only_the_measured_numbers(
    diagnoser: PhysicsDiagnoser,
) -> None:
    doubled = diagnoser.with_noise(2.0)
    added = np.diag(doubled.covariance - diagnoser.covariance)
    expected = 3.0 * diagnoser.measurement_noise_mm**2 * diagnoser.measured_columns
    assert added == pytest.approx(expected)
    assert doubled.measurement_noise_mm == pytest.approx(
        2.0 * diagnoser.measurement_noise_mm
    )
    assert diagnoser.with_noise(1.0).covariance == pytest.approx(diagnoser.covariance)


def test_unknown_noise_is_recovered_and_one_candidate_is_the_plain_evidence(
    source: DataSource, diagnoser: PhysicsDiagnoser
) -> None:
    rng = np.random.default_rng(5)
    quiet = 0.1 * rng.standard_normal((4, source.layout.size))
    quiet[:, source.layout.size - source.layout.stereo_count :] = 0.0
    loud = 4.0 * quiet
    evidence, chosen = evidence_at_unknown_noise(
        diagnoser, np.concatenate([quiet, loud]), (1.0, 4.0)
    )
    assert chosen.tolist() == [1.0] * 4 + [4.0] * 4
    assert evidence[:4] == pytest.approx(log_evidence(diagnoser, quiet))
    only, _ = evidence_at_unknown_noise(diagnoser, quiet, (1.0,))
    assert only == pytest.approx(log_evidence(diagnoser, quiet))


def test_designed_surveys_hold_the_surveys_of_the_data_sets(
    source: DataSource,
) -> None:
    # A seed sequence hands out new children at every use: one for each set.
    run = RunSettings(1, 4)
    plain = generate_set(source, np.random.SeedSequence(11), 1, run)
    rows, labels, fractions = designed_surveys(
        DesignedSource(source, EXTENDED), np.random.SeedSequence(11), 1, run
    )
    size = source.layout.size
    assert rows.shape == (len(plain), size + EXTENDED.extra_count(2))
    assert rows[:, :size] == pytest.approx(plain.features_mm)
    assert labels.tolist() == plain.labels.tolist()
    assert fractions == pytest.approx(plain.fractions)
    # Imaging faults move the pin on the detectors; arm faults do not.
    keys = list(source.class_keys)
    assert np.abs(rows[keys.index("imager_shift_both"), -4:]).max() > 1.0
