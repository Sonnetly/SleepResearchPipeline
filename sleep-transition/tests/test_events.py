"""Explicit onset, fixed-lag sampling and missing data must stay distinguishable."""
import pandas as pd
import pytest

from sleep_transition.event_analysis import analyze_events
from sleep_transition.models import AnalysisBundle


def test_event_probability_includes_self_pairs(tmp_path, write_scores, analyze):
    write_scores(tmp_path / "M01_stim_scores.tsv", [1]*4 + [2]*3 + [1]*4)
    bundle, config = analyze()
    events = tmp_path / "events.csv"
    events.write_text("mouse_id,condition,event_id,onset_seconds,duration_seconds\nM01,stim,E1,40,10\n")
    config["events"].update(path=str(events),pre_seconds=10,post_seconds=20,bin_seconds=10)
    result = analyze_events(bundle, config)
    probabilities = result["probabilities"]
    first = probabilities.query("relative_time_s == 0 and transition == 'W_to_NR'").iloc[0]
    persistence = probabilities.query("relative_time_s == 10 and transition == 'NR_to_NR'").iloc[0]
    assert first.valid_source_pairs == 1
    assert first.probability == 1
    assert persistence.probability == 1


def test_duplicate_event_onset_is_not_an_extra_trial(tmp_path, write_scores, analyze):
    write_scores(tmp_path / "M01_stim_scores.tsv", [1]*4 + [2]*3 + [1]*4)
    bundle, config = analyze()
    events = tmp_path / "events.csv"
    events.write_text("mouse_id,condition,event_id,onset_seconds\nM01,stim,E1,40\nM01,stim,E2,40\n")
    config["events"]["path"] = str(events)
    with pytest.raises(ValueError, match="duplicate onset"):
        analyze_events(bundle, config)


def test_disagreeing_onset_clock_and_seconds_is_error(tmp_path, write_scores, analyze):
    write_scores(tmp_path / "M01_stim_scores.tsv", [1]*4 + [2]*3 + [1]*4)
    bundle, config = analyze()
    events = tmp_path / "events.csv"
    events.write_text("mouse_id,condition,onset_seconds,onset_local\nM01,stim,40,2026-11-29 07:00:50\n")
    config["events"]["path"] = str(events)
    with pytest.raises(ValueError, match="disagree"):
        analyze_events(bundle, config)


def test_event_pair_does_not_bridge_missing_score(tmp_path, write_scores, analyze):
    write_scores(tmp_path / "M01_stim_scores.tsv", [1,1,2,2,2,1,1],
                 offsets=[0,10,30,40,50,60,70])
    bundle, config = analyze()
    events = tmp_path / "events.csv"
    events.write_text("mouse_id,condition,onset_seconds\nM01,stim,30\n")
    config["events"].update(path=str(events),pre_seconds=0,post_seconds=10,bin_seconds=10)
    result = analyze_events(bundle, config)
    row = result["trials"].query("relative_time_s == 0").iloc[0]
    assert not row.valid_pair
    assert row.invalid_reason


def test_event_group_mean_weights_mice_not_trial_counts(tmp_path, write_scores, analyze):
    write_scores(tmp_path / "M01_stim_scores.tsv", [1]*4 + [2]*4 + [1]*12)
    write_scores(tmp_path / "M02_stim_scores.tsv", [1]*20)
    bundle, config = analyze()
    events = tmp_path / "events.csv"
    events.write_text("mouse_id,condition,event_id,onset_seconds\n"
                      "M01,stim,E1,40\nM01,stim,E2,120\nM02,stim,E1,40\n")
    config["events"].update(path=str(events), pre_seconds=0, post_seconds=10, bin_seconds=10)
    result = analyze_events(bundle, config)
    row = result["group_summary"].query("relative_time_s == 0 and transition == 'W_to_NR'").iloc[0]
    assert row.n_mice == 2
    assert row.mean_probability == pytest.approx(.25)
    assert row.total_transition_count / row.total_valid_source_pairs == pytest.approx(1/3)


def test_event_without_session_rejects_ambiguous_recording(tmp_path, write_scores, analyze, config):
    write_scores(tmp_path / "one.tsv", [1]*4 + [2]*4)
    write_scores(tmp_path / "two.tsv", [1]*4 + [2]*4)
    manifest = tmp_path / "manifest.csv"
    manifest.write_text("path,mouse_id,condition,session_id\none.tsv,M01,stim,A\ntwo.tsv,M01,stim,B\n")
    config["input"]["manifest"] = str(manifest)
    bundle, config = analyze()
    events = tmp_path / "events.csv"
    events.write_text("mouse_id,condition,onset_seconds\nM01,stim,40\n")
    config["events"]["path"] = str(events)
    with pytest.raises(ValueError, match="ambiguous"):
        analyze_events(bundle, config)


def test_events_are_explicitly_disabled_without_onsets(config):
    result = analyze_events(AnalysisBundle(recordings=[]), config)
    assert result["trials"].empty
    assert result["status"].iloc[0].status == "disabled"
