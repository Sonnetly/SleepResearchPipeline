"""Bout qualification, actual adjacency, and non-equivalent denominators."""
import math

import pandas as pd
import pytest

from sleep_transition.bouts import extract_bouts
from sleep_transition.io import load_recordings


def metric(bundle, transition, mode="raw", window="whole"):
    rows = bundle.metrics.loc[(bundle.metrics.transition == transition)
                              & (bundle.metrics["mode"] == mode)
                              & (bundle.metrics.window_id == window)]
    assert len(rows) == 1
    return rows.iloc[0]


def test_thirty_seconds_is_genuine_twenty_is_not(tmp_path, config, write_scores):
    write_scores(tmp_path / "M01_stim_scores.tsv", [1]*4 + [2]*3 + [1]*2 + [2]*4 + [1]*4)
    record, = load_recordings(config)
    bouts, _ = extract_bouts(record, config)
    stage = bouts.query("state_space == 'stage'")
    assert stage.query("state == 'NR' and duration_s == 30").qualification.iloc[0] == "yes"
    assert stage.query("state == 'W' and duration_s == 20").qualification.iloc[0] == "no"


def test_sleep_merge_precedes_threshold(tmp_path, config, write_scores):
    write_scores(tmp_path / "M01_stim_scores.tsv", [1]*4 + [2]*2 + [3]*2 + [1]*4)
    record, = load_recordings(config)
    bouts, _ = extract_bouts(record, config)
    stage = bouts.query("state_space == 'stage' and state != 'W'")
    binary = bouts.query("state_space == 'binary' and state == 'S'")
    assert stage.duration_s.tolist() == [20, 20]
    assert stage.qualification.tolist() == ["no", "no"]
    assert binary.duration_s.tolist() == [40]
    assert binary.qualification.tolist() == ["yes"]


def test_short_intermediate_bout_never_creates_transition(tmp_path, write_scores, analyze):
    write_scores(tmp_path / "M01_stim_scores.tsv", [1]*4 + [2]*4 + [1]*2 + [3]*4 + [1]*4)
    bundle, _ = analyze()
    assert metric(bundle, "NR_to_R").transition_count == 0
    assert metric(bundle, "NR_to_W", "genuine_source").transition_count == 1
    assert metric(bundle, "NR_to_W", "genuine_both").transition_count == 0
    assert metric(bundle, "W_to_NR", "genuine_source").transition_count == 1


def test_gap_does_not_connect_wake_to_nrem(tmp_path, write_scores, analyze):
    write_scores(tmp_path / "M01_stim_scores.tsv", [1, 1, 2, 2, 2, 1, 1],
                 offsets=[0, 10, 30, 40, 50, 60, 70])
    bundle, _ = analyze()
    assert metric(bundle, "W_to_NR").transition_count == 0
    assert metric(bundle, "NR_to_W").transition_count == 1
    assert bundle.epochs.query("state == 'UNKNOWN'").eval("end_s - start_s").sum() == 10


def test_unscored_epoch_does_not_bridge(tmp_path, write_scores, analyze):
    write_scores(tmp_path / "M01_stim_scores.tsv", [1]*3 + [255] + [2]*3 + [1]*3)
    bundle, _ = analyze()
    assert metric(bundle, "W_to_NR").transition_count == 0
    assert metric(bundle, "NR_to_W").transition_count == 1


def test_rate_count_probability_and_exit_fraction_differ(tmp_path, write_scores, analyze):
    # W30 -> NR30 -> R30 -> W30: NR has three valid next pairs,
    # one actual exit, and 30 seconds of exposure.
    write_scores(tmp_path / "M01_stim_scores.tsv", [1]*3 + [2]*3 + [3]*3 + [1]*3)
    bundle, _ = analyze()
    nr_r = metric(bundle, "NR_to_R")
    assert nr_r.transition_count == 1
    assert nr_r.source_seconds == 30
    assert nr_r.source_time_rate_per_hour == pytest.approx(120)
    assert nr_r.recording_frequency_per_hour == pytest.approx(30)
    assert nr_r.epoch_transition_probability == pytest.approx(1/3)
    assert nr_r.exit_destination_fraction == 1


def test_bout_crosses_bin_without_becoming_short(tmp_path, write_scores, analyze):
    # Known-onset NR40 starts 20s before the hour and exits 20s after it.
    write_scores(tmp_path / "M01_stim_scores.tsv", [1,1,2,2,2,2,1,1],
                 start="2026-11-29 07:59:20")
    bundle, _ = analyze()
    nr = bundle.bouts.query("state_space == 'stage' and state == 'NR'")
    assert nr.duration_s.tolist() == [40]
    assert nr.qualification.tolist() == ["yes"]
    bybin = bundle.metrics.loc[(bundle.metrics.transition == "NR_to_W")
                               & (bundle.metrics["mode"] == "genuine_source")
                               & (bundle.metrics.window_kind == "bin")].sort_values("bin_index")
    assert bybin.source_seconds.tolist() == [20, 20]
    assert bybin.transition_count.tolist() == [0, 1]
    assert bybin.transition_count.sum() == metric(bundle, "NR_to_W", "genuine_source").transition_count


def test_zero_exposure_is_na_observed_zero_is_zero(tmp_path, write_scores, analyze):
    write_scores(tmp_path / "M01_stim_scores.tsv", [1]*6)
    bundle, _ = analyze()
    assert math.isnan(metric(bundle, "NR_to_R").source_time_rate_per_hour)
    assert metric(bundle, "W_to_NR").source_time_rate_per_hour == 0


def test_bin_boundary_transition_counted_once(tmp_path, write_scores, analyze):
    write_scores(tmp_path / "M01_stim_scores.tsv", [1,1,1,1,2,2,2,2],
                 start="2026-11-29 07:59:20")
    bundle, _ = analyze()
    bins = bundle.metrics.loc[(bundle.metrics.transition == "W_to_NR")
                              & (bundle.metrics["mode"] == "raw")
                              & (bundle.metrics.window_kind == "bin")].sort_values("bin_index")
    assert bins.transition_count.tolist() == [0, 1]
    assert bins.source_seconds.tolist() == [40, 0]
    assert pd.isna(bins.iloc[1].source_time_rate_per_hour)


def test_unknown_destination_qualification_reports_bounds(tmp_path, write_scores, analyze):
    # NR is right-censored after only 20 observed seconds; it is not proven short.
    write_scores(tmp_path / "M01_stim_scores.tsv", [1]*4 + [2]*2)
    bundle, _ = analyze()
    source = metric(bundle, "W_to_NR", "genuine_source")
    both = metric(bundle, "W_to_NR", "genuine_both")
    assert source.transition_count == 1
    assert both.unknown_transition_count == 1
    assert both.accepted_transition_count == 0
    assert pd.isna(both.transition_count)
    assert pd.isna(both.source_time_rate_per_hour)
    assert both.source_rate_lower == 0
    assert both.source_rate_upper == pytest.approx(90)


def test_raw_binary_count_identities(tmp_path, write_scores, analyze):
    write_scores(tmp_path / "M01_stim_scores.tsv", [1]*3 + [2]*3 + [3]*3 + [1]*3 + [3]*3 + [1]*3)
    bundle, _ = analyze({"analysis": {"report_transitions": [
        "W_to_S", "S_to_W", "W_to_NR", "W_to_R", "NR_to_W", "NR_to_R", "R_to_W", "R_to_NR"]}})
    assert metric(bundle, "W_to_S").transition_count == (
        metric(bundle, "W_to_NR").transition_count + metric(bundle, "W_to_R").transition_count)
    assert metric(bundle, "S_to_W").transition_count == (
        metric(bundle, "NR_to_W").transition_count + metric(bundle, "R_to_W").transition_count)
