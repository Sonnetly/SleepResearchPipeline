"""Input and wall-clock boundaries with hand-computed exposures."""
from copy import deepcopy

import pytest

from sleep_transition.io import load_recordings
from sleep_transition.timebase import build_windows


def test_high_score_codes_preserved_and_mapped(tmp_path, config, write_scores):
    write_scores(tmp_path / "M01_stim_scores.tsv", [1, 129, 2, 130, 3, 131])
    record, = load_recordings(config)
    active = record.epochs.query("end_s > start_s")
    assert active.state.tolist() == ["W", "W", "NR", "NR", "R", "R"]
    assert active.raw_code.tolist() == [1, 129, 2, 130, 3, 131]
    assert record.epoch_seconds == 10


def test_1081_rows_do_not_create_10810_seconds(tmp_path, config, write_scores):
    write_scores(tmp_path / "M01_stim_scores.tsv", [1] * 1080,
                 start="2026-11-29 06:59:58")
    config["analysis"]["window"] = {"basis": "zt", "start": 0, "end": 3}
    record, = load_recordings(config)
    assert record.qc["n_rows"] == 1081
    assert record.end_seconds == 10800
    assert (record.epochs.end_s - record.epochs.start_s).sum() == 10800
    windows = build_windows(record, config)
    whole = windows.query("window_kind == 'whole'").iloc[0]
    assert whole.bin_start_s == 2
    assert whole.bin_end_s == 10802
    assert whole.expected_seconds == 10800
    assert whole.valid_seconds == 10798
    assert windows.query("window_kind == 'bin'").valid_seconds.tolist() == [3600, 3600, 3598]


def test_full_last_epoch_is_explicit_alternative(tmp_path, config, write_scores):
    write_scores(tmp_path / "M01_stim_scores.tsv", [1] * 1080,
                 start="2026-11-29 06:59:58")
    config["analysis"]["window"] = {"basis": "zt", "start": 0, "end": 3}
    config["time"]["final_epoch_policy"] = "full_last_epoch"
    record, = load_recordings(config)
    assert record.end_seconds == 10810
    whole = build_windows(record, config).query("window_kind == 'whole'").iloc[0]
    assert whole.valid_seconds == 10800


def test_ambiguous_twenty_second_steps_reject_expected_ten(tmp_path, config, write_scores):
    write_scores(tmp_path / "M01_stim_scores.tsv", [1, 2, 3], epoch=20)
    with pytest.raises(ValueError, match="epoch.*expected"):
        load_recordings(config)


def test_duplicate_time_is_error(tmp_path, config, write_scores):
    write_scores(tmp_path / "M01_stim_scores.tsv", [1, 2, 3], offsets=[0, 10, 10], end_seconds=20)
    with pytest.raises(ValueError, match="duplicate|decreasing"):
        load_recordings(config)


def test_unknown_code_is_not_silently_wake(tmp_path, config, write_scores):
    write_scores(tmp_path / "M01_stim_scores.tsv", [1, 42, 2])
    with pytest.raises(ValueError, match="unrecognized score"):
        load_recordings(config)


def test_no_experiment_specific_alias_without_config(tmp_path, config, write_scores):
    write_scores(tmp_path / "MouseRaw01_stim_scores.tsv", [1, 2, 1])
    record, = load_recordings(config)
    assert record.mouse_id == "MouseRaw01"
    assert not record.qc["alias_applied"]
    config["input"]["mouse_id_aliases"] = {"MouseRaw01": "Mouse01"}
    record, = load_recordings(config)
    assert record.mouse_id == "Mouse01"
    assert record.raw_mouse_id == "MouseRaw01"
    assert record.qc["alias_applied"]


def test_manifest_relative_paths_and_session_ids(tmp_path, config, write_scores):
    folder = tmp_path / "임의 실험 폴더"
    write_scores(folder / "export one.tsv", [1, 2, 1])
    write_scores(folder / "export two.tsv", [1, 3, 1])
    manifest = folder / "manifest.tsv"
    manifest.write_text("path\tmouse_id\tcondition\tsession_id\n"
                        "export one.tsv\tMouseA\tBASE\tday1\n"
                        "export two.tsv\tMouseA\tBASE\tday2\n", encoding="utf-8")
    config["input"]["manifest"] = str(manifest)
    records = load_recordings(config)
    assert {r.session_id for r in records} == {"day1", "day2"}
    assert all(r.condition == "base" for r in records)
    assert all(r.path.parent == folder for r in records)


def test_clock_window_crosses_midnight(tmp_path, config, write_scores):
    write_scores(tmp_path / "M01_base_scores.tsv", [1] * 720,
                 start="2026-11-29 23:00:00")
    config["analysis"]["window"] = {"basis": "clock", "start": "23:30", "end": "00:30"}
    record, = load_recordings(config)
    whole = build_windows(record, config).query("window_kind == 'whole'").iloc[0]
    assert whole.bin_start_s == 1800
    assert whole.bin_end_s == 5400
    assert whole.valid_seconds == 3600


def test_same_zt_bin_keeps_same_index_with_different_recording_starts(tmp_path, config, write_scores):
    write_scores(tmp_path / "M01_stim_scores.tsv", [1]*361, start="2026-11-29 06:59:58")
    write_scores(tmp_path / "M02_stim_scores.tsv", [1]*360, start="2026-11-29 07:00:08")
    records = load_recordings(config)
    for record in records:
        bins = build_windows(record, config).query("window_kind == 'bin'")
        zt_zero = bins.loc[bins.nominal_zt_start == 0]
        assert len(zt_zero) == 1
        assert zt_zero.iloc[0].bin_index == 0


def test_short_fragment_is_not_a_complete_hour_for_group_plot(tmp_path, write_scores, analyze):
    write_scores(tmp_path / "M01_stim_scores.tsv", [1]*30, start="2026-11-29 07:05:00")
    bundle, _ = analyze()
    bins = bundle.windows.query("window_kind == 'bin'")
    assert len(bins) == 1
    assert bins.iloc[0].coverage == 1  # All of the requested five minutes observed.
    assert bins.iloc[0].nominal_bin_coverage == pytest.approx(300/3600)
    assert not bundle.metrics.query("window_kind == 'bin'").group_eligible.any()
