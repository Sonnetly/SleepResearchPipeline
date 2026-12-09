"""Known-answer censoring/competition examples, independent of implementation."""
import pytest

from sleep_transition.survival import analyze_survival


def group_rows(table, *, mode="raw", state="NR", cohort="whole"):
    return table.loc[(table["mode"] == mode) & (table.state == state)
                     & (table.state_space == "stage") & (table.cohort == cohort)
                     & (table.condition == "stim")]


def test_known_answer_km_and_competing_cif(tmp_path, write_scores, analyze):
    # Three known NR onsets. Exits at ages 10 (W), 20 (R), and last assessable
    # boundary censored at 20 (observed NR exposure extends to 30).
    write_scores(tmp_path / "M01_stim_scores.tsv", [1,2,1])
    write_scores(tmp_path / "M02_stim_scores.tsv", [1,2,2,3])
    write_scores(tmp_path / "M03_stim_scores.tsv", [1,2,2,2])
    bundle, config = analyze()
    result = analyze_survival(bundle, config)
    inputs = group_rows(result["inputs"])
    assert sorted(zip(inputs.duration_s, inputs.event)) == [(10,1),(20,0),(20,1)]
    curve = group_rows(result["curves"])
    assert curve.loc[curve.time_s == 10, "survival"].iloc[-1] == pytest.approx(2/3)
    assert curve.loc[curve.time_s == 20, "survival"].iloc[-1] == pytest.approx(1/3)
    cif = group_rows(result["cif"])
    for target in ["W", "R"]:
        rows = cif.loc[cif.destination == target].sort_values("time_s")
        assert rows.cumulative_incidence.iloc[-1] == pytest.approx(1/3)
    assert cif.groupby("time_s").cumulative_incidence.sum().max() <= 1 + 1e-12


def test_genuine_includes_exit_at_exactly_thirty(tmp_path, write_scores, analyze):
    write_scores(tmp_path / "M01_stim_scores.tsv", [1]*4 + [2]*3 + [1]*4)
    bundle, config = analyze()
    result = analyze_survival(bundle, config)
    genuine = group_rows(result["inputs"], mode="genuine_source")
    assert len(genuine) == 1
    assert genuine.iloc[0].duration_s == 30
    assert genuine.iloc[0].entry_s == 20
    assert genuine.iloc[0].event == 1
    curve = group_rows(result["curves"], mode="genuine_source")
    assert curve.loc[curve.time_s == 30, "survival"].iloc[-1] == 0


def test_first_unknown_onset_excluded_from_survival(tmp_path, write_scores, analyze):
    write_scores(tmp_path / "M01_stim_scores.tsv", [2]*4 + [1]*4)
    bundle, config = analyze()
    result = analyze_survival(bundle, config)
    assert group_rows(result["inputs"]).empty
    # The same observed state time remains available for descriptive rates.
    rates = bundle.metrics.query("transition == 'NR_to_W' and mode == 'raw' and window_id == 'whole'")
    assert rates.iloc[0].transition_count == 1
    assert rates.iloc[0].source_seconds == 40


def test_short_destination_is_real_event_not_censor(tmp_path, write_scores, analyze):
    write_scores(tmp_path / "M01_stim_scores.tsv", [1]*4 + [2]*4 + [3] + [1]*4)
    bundle, config = analyze()
    result = analyze_survival(bundle, config)
    inputs = group_rows(result["inputs"], mode="genuine_source")
    assert len(inputs) == 1
    assert inputs.iloc[0].event == 1
    assert inputs.iloc[0].destination == "R"
    assert not (result["inputs"]["mode"] == "genuine_both").any()


def test_target_end_censors_before_outside_exit(tmp_path, write_scores, analyze):
    write_scores(tmp_path / "M01_stim_scores.tsv", [1]*2 + [2]*8 + [1]*2)
    bundle, config = analyze({"analysis": {"window": {"basis": "recording", "start": 0, "end": 60}}})
    result = analyze_survival(bundle, config)
    inputs = group_rows(result["inputs"])
    assert len(inputs) == 1
    assert inputs.iloc[0].event == 0
    assert inputs.iloc[0].duration_s <= 40
    assert "target" in inputs.iloc[0].censor_reason


def test_small_mouse_count_does_not_get_naive_group_ci(tmp_path, write_scores, analyze):
    write_scores(tmp_path / "M01_stim_scores.tsv", [1]*3 + [2]*3 + [1]*3)
    bundle, config = analyze()
    result = analyze_survival(bundle, config)
    curve = group_rows(result["curves"])
    assert curve.ci_lower.isna().all()
    assert curve.ci_upper.isna().all()
