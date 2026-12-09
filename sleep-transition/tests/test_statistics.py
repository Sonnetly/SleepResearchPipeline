"""Inference units and multiplicity have independently checked expectations."""
import numpy as np
import pandas as pd
import pytest

from sleep_transition.models import AnalysisBundle
from sleep_transition.statistics import _adjust_pvalues, analyze_comparisons


def test_benjamini_hochberg_known_answer():
    result = _adjust_pvalues(pd.DataFrame({"p_value": [.01,.04,.03,np.nan]}), "benjamini_hochberg")
    assert result.p_adjusted.iloc[:3].tolist() == pytest.approx([.03,.04,.04])
    assert pd.isna(result.p_adjusted.iloc[3])


def test_holm_known_answer():
    result = _adjust_pvalues(pd.DataFrame({"p_value": [.01,.04,.03,np.nan]}), "holm")
    assert result.p_adjusted.iloc[:3].tolist() == pytest.approx([.03,.06,.06])


def test_repeated_sessions_are_not_extra_mice(config):
    rows = []
    for mouse, condition, session, count in [
        ("M01","sham","D1",0), ("M01","sham","D2",100),
        ("M01","stim","D1",50), ("M02","sham","D1",0), ("M02","stim","D1",0),
    ]:
        rows.append(dict(mouse_id=mouse,condition=condition,session_id=session,
                         state_space="stage",mode="raw",window_kind="whole",bin_label="whole",
                         transition="W_to_NR",transition_count=count,
                         source_time_rate_per_hour=count,recording_frequency_per_hour=count,
                         epoch_transition_probability=.1,exit_destination_fraction=.5,
                         qc_status="complete",coverage=1,source_seconds=3600,valid_seconds=3600,
                         epoch_seconds=10))
    bundle = AnalysisBundle(recordings=[],metrics=pd.DataFrame(rows))
    result = analyze_comparisons(bundle, {"inputs": pd.DataFrame()}, config)
    row = result["paired"].query("metric == 'transition_count'").iloc[0]
    assert row.n_mice == 2
    assert row.reference_mean == 25
    assert row.condition_mean == 25
    assert row.effect_difference == 0
    assert row.status == "skipped"
    assert "insufficient" in row.reason
