"""Exposure-aware transition metrics over full-recording bouts and exact bins."""
from __future__ import annotations

import math

import numpy as np
import pandas as pd

from .bouts import extract_bouts
from .models import AnalysisBundle, Recording
from .timebase import build_windows


METRIC_COLUMNS = ["recording_id", "mouse_id", "condition", "session_id", "mode", "window_id", "window_kind",
                  "bin_index", "bin_label", "zt_start", "zt_end", "transition", "source", "target", "state_space",
                  "transition_count", "unknown_transition_count", "source_seconds", "valid_seconds", "coverage", "qc_status",
                  "source_time_rate_per_hour", "source_rate_lower", "source_rate_upper", "recording_frequency_per_hour",
                  "epoch_transition_probability", "valid_source_pairs", "exit_destination_fraction", "source_exit_count",
                  "accepted_transition_count", "rejected_target_transition_count", "unknown_source_transition_count", "group_eligible",
                  "epoch_seconds", "zero_source_exposure_event"]
SUMMARY_COLUMNS = ["recording_id", "mouse_id", "condition", "session_id", "state_space", "window_id", "window_kind",
                   "bin_index", "bin_label", "mode", "state", "state_seconds", "state_fraction", "bout_count",
                   "complete_bout_count", "mean_bout_duration_s", "median_bout_duration_s", "incomplete_bout_count", "epoch_seconds"]
PAIR_COLUMNS = ["state_space", "time_s", "source", "target", "source_qualification", "target_qualification"]
NOMINAL_COLUMNS = ["nominal_bin_start_s", "nominal_bin_end_s", "nominal_zt_start", "nominal_zt_end",
                   "nominal_bin_seconds", "nominal_bin_coverage"]
METRIC_COLUMNS += NOMINAL_COLUMNS
SUMMARY_COLUMNS += NOMINAL_COLUMNS


def _overlap(table: pd.DataFrame, a: float, b: float) -> float:
    if table.empty:
        return 0.0
    return float(np.maximum(0.0, np.minimum(table["end_s"].to_numpy(float), b) - np.maximum(table["start_s"].to_numpy(float), a)).sum())


def _pairs(recording: Recording, bouts: pd.DataFrame) -> pd.DataFrame:
    """Observed source-next pairs, including persistence, assigned by next onset."""
    epochs = recording.epochs.loc[recording.epochs.end_s > recording.epochs.start_s + 1e-9].sort_values("start_s", kind="stable")
    rows = list(epochs.itertuples(index=False))
    result = []
    for space in ("stage", "binary"):
        selected = bouts.loc[bouts.state_space == space].sort_values("start_s")
        starts = selected.start_s.to_numpy(float)
        bout_rows = list(selected.itertuples(index=False))
        def find(epoch):
            index = int(np.searchsorted(starts, epoch.start_s + 1e-8, side="right") - 1)
            if index < 0 or index >= len(bout_rows):
                return None
            candidate = bout_rows[index]
            return candidate if candidate.start_s <= epoch.start_s + 1e-7 and candidate.end_s >= epoch.end_s - 1e-7 else None
        for source, target in zip(rows, rows[1:]):
            if source.state == "UNKNOWN" or target.state == "UNKNOWN" or abs(source.end_s - target.start_s) > 1e-7:
                continue
            source_bout, target_bout = find(source), find(target)
            if source_bout is None or target_bout is None:
                continue
            result.append(dict(state_space=space, time_s=float(target.start_s), source=source_bout.state,
                               target=target_bout.state, source_qualification=source_bout.qualification,
                               target_qualification=target_bout.qualification))
    return pd.DataFrame(result, columns=PAIR_COLUMNS)


def _recording_status(recording: Recording, windows: pd.DataFrame, config: dict) -> str:
    whole = windows.loc[windows.window_kind == "whole"].iloc[0]
    epochs = recording.epochs.loc[recording.epochs.end_s > recording.epochs.start_s + 1e-9]
    requested_start, requested_end = float(whole.bin_start_s), float(whole.bin_end_s)
    available_start = float(epochs.start_s.min()) if not epochs.empty else 0.0
    available_end = float(epochs.end_s.max()) if not epochs.empty else 0.0
    overlap = max(0.0, min(requested_end, available_end) - max(requested_start, available_start))
    missing_start = max(0.0, min(requested_end, available_start) - requested_start)
    missing_end = max(0.0, requested_end - max(requested_start, available_end))
    edge_loss = missing_start + missing_end
    internal_loss = max(0.0, overlap - float(whole.valid_seconds))
    accepted_loss = float(config["analysis"]["max_edge_loss_epochs"]) * recording.epoch_seconds
    if internal_loss > 1e-7 or overlap <= 0 or max(missing_start, missing_end) > accepted_loss + 1e-7:
        status = "review_required"
    elif edge_loss > 1e-7:
        status = "accepted_with_edge_loss"
    else:
        status = "complete"
    recording.qc.update(status=status, qc_status=status, window_start_s=requested_start,
                        window_end_s=requested_end, expected_seconds=float(whole.expected_seconds),
                        valid_seconds=float(whole.valid_seconds), coverage=float(whole.coverage),
                        edge_loss_seconds=edge_loss, missing_start_seconds=missing_start,
                        missing_end_seconds=missing_end, internal_unknown_seconds=internal_loss,
                        group_eligible=status in {"complete", "accepted_with_edge_loss"})
    return status


def _fraction(numerator: float, denominator: float) -> float:
    return numerator / denominator if denominator > 0 and math.isfinite(numerator) else math.nan


def _analyze_one(recording: Recording, bouts: pd.DataFrame, transitions: pd.DataFrame,
                 windows: pd.DataFrame, config: dict) -> tuple[list[dict], list[dict]]:
    pairs = _pairs(recording, bouts)
    status = _recording_status(recording, windows, config)
    identity = dict(recording_id=recording.recording_id, mouse_id=recording.mouse_id,
                    condition=recording.condition, session_id=recording.session_id)
    metrics, summaries = [], []
    for window in windows.itertuples(index=False):
        a, b = float(window.bin_start_s), float(window.bin_end_s)
        win = {key: getattr(window, key) for key in ("window_id", "window_kind", "bin_index", "bin_label")}
        win.update(zt_start=window.zt_start, zt_end=window.zt_end)
        win.update({key: getattr(window, key) for key in NOMINAL_COLUMNS})
        events = transitions.loc[(transitions.time_s >= a) & (transitions.time_s < b)]
        next_pairs = pairs.loc[(pairs.time_s >= a) & (pairs.time_s < b)]
        for mode in ("raw", "genuine_source", "genuine_both"):
            for name in config["analysis"]["report_transitions"]:
                source, target = name.split("_to_")
                space = "binary" if "S" in (source, target) else "stage"
                all_source_bouts = bouts.loc[(bouts.state_space == space) & (bouts.state == source)]
                eligible_bouts = all_source_bouts if mode == "raw" else all_source_bouts.loc[all_source_bouts.qualification == "yes"]
                exposure = _overlap(eligible_bouts, a, b)
                exits = events.loc[(events.state_space == space) & (events.source == source)]
                source_pairs = next_pairs.loc[(next_pairs.state_space == space) & (next_pairs.source == source)]
                unknown_source = int(((exits.target == target) & (exits.source_qualification == "unknown")).sum()) if mode != "raw" else 0
                if mode != "raw":
                    exits = exits.loc[exits.source_qualification == "yes"]
                    source_pairs = source_pairs.loc[source_pairs.source_qualification == "yes"]
                matching = exits.loc[exits.target == target]
                unknown_target = 0
                rejected = 0
                if mode == "genuine_both":
                    unknown_target = int((matching.target_qualification == "unknown").sum())
                    rejected = int((matching.target_qualification == "no").sum())
                    matching = matching.loc[matching.target_qualification == "yes"]
                accepted = len(matching)
                # An unresolved target is missing outcome qualification, not a zero.
                count = math.nan if unknown_target else accepted
                rate = 3600.0 * _fraction(count, exposure)
                lower = 3600.0 * _fraction(accepted, exposure)
                upper = 3600.0 * _fraction(accepted + unknown_target, exposure)
                n_pairs, n_exits = len(source_pairs), len(exits)
                # With the same event/pair boundary convention, the off-diagonal
                # pair numerator equals the corresponding transition count.
                probability = _fraction(count, n_pairs)
                eligible_group = status in {"complete", "accepted_with_edge_loss"}
                if window.window_kind == "bin":
                    eligible_group = eligible_group and window.nominal_bin_coverage >= config["analysis"]["min_bin_coverage"] - 1e-12
                metrics.append(dict(**identity, **win, mode=mode, transition=name, source=source, target=target,
                                    state_space=space, transition_count=count, accepted_transition_count=accepted,
                                    unknown_transition_count=unknown_target,
                                    unknown_source_transition_count=unknown_source,
                                    rejected_target_transition_count=rejected,
                                    source_seconds=exposure, valid_seconds=float(window.valid_seconds),
                                    coverage=float(window.coverage), qc_status=status,
                                    source_time_rate_per_hour=rate, source_rate_lower=lower, source_rate_upper=upper,
                                    recording_frequency_per_hour=3600.0 * _fraction(count, float(window.valid_seconds)),
                                    epoch_transition_probability=probability, valid_source_pairs=n_pairs,
                                    exit_destination_fraction=_fraction(count, n_exits), source_exit_count=n_exits,
                                    group_eligible=eligible_group, epoch_seconds=recording.epoch_seconds,
                                    zero_source_exposure_event=exposure <= 0 and accepted + unknown_target > 0))
            for space, states in (("stage", ("W", "NR", "R")), ("binary", ("W", "S"))):
                for state in states:
                    state_bouts = bouts.loc[(bouts.state_space == space) & (bouts.state == state)]
                    if mode != "raw":
                        state_bouts = state_bouts.loc[state_bouts.qualification == "yes"]
                    exposure = _overlap(state_bouts, a, b)
                    cohort = state_bouts.loc[state_bouts.onset_known & (state_bouts.start_s >= a) & (state_bouts.start_s < b)]
                    complete = cohort.loc[cohort.exit_known]
                    # Censored lower bounds are not inserted as exact durations.
                    durations = complete.duration_s
                    summaries.append(dict(**identity, **{k: v for k, v in win.items() if k not in {"zt_start", "zt_end"}},
                                          state_space=space, mode=mode, state=state, state_seconds=exposure,
                                          state_fraction=_fraction(exposure, float(window.valid_seconds)),
                                          bout_count=len(cohort), complete_bout_count=len(complete),
                                          incomplete_bout_count=len(cohort) - len(complete),
                                          mean_bout_duration_s=float(durations.mean()) if len(durations) else math.nan,
                                          median_bout_duration_s=float(durations.median()) if len(durations) else math.nan,
                                          epoch_seconds=recording.epoch_seconds))
    return metrics, summaries


def analyze_recordings(recordings: list[Recording], config: dict) -> AnalysisBundle:
    """Return auditable intermediate tables and all recording/bin-level metrics."""
    if not recordings:
        raise ValueError("No recordings to analyze")
    all_bouts, all_transitions, all_windows, metric_rows, summary_rows = [], [], [], [], []
    for recording in recordings:
        bouts, transitions = extract_bouts(recording, config)
        windows = build_windows(recording, config)
        rows, summaries = _analyze_one(recording, bouts, transitions, windows, config)
        all_bouts.append(bouts)
        all_transitions.append(transitions)
        all_windows.append(windows)
        metric_rows.extend(rows)
        summary_rows.extend(summaries)
    return AnalysisBundle(recordings=recordings,
                          epochs=pd.concat([r.epochs for r in recordings], ignore_index=True),
                          bouts=pd.concat(all_bouts, ignore_index=True),
                          transitions=pd.concat(all_transitions, ignore_index=True),
                          windows=pd.concat(all_windows, ignore_index=True),
                          metrics=pd.DataFrame(metric_rows, columns=METRIC_COLUMNS),
                          state_summary=pd.DataFrame(summary_rows, columns=SUMMARY_COLUMNS),
                          qc=pd.DataFrame([r.qc for r in recordings]))
