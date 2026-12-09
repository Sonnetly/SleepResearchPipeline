"""Bout survival with explicit discrete entry and competing destinations.

Curves pool bouts for description. Confidence intervals resample whole mice;
neither bouts nor epochs are treated as independent biological replicates.
"""
from __future__ import annotations

import math
from collections import Counter
from typing import Any

import numpy as np
import pandas as pd

from .models import AnalysisBundle


GROUP_KEYS = ["state_space", "state", "mode", "cohort", "condition"]
INPUT_COLUMNS = [
    "recording_id", "mouse_id", "condition", "session_id", "state_space",
    "state", "mode", "cohort", "bout_id", "duration_s", "event",
    "destination", "entry_s", "exposure_s", "censor_reason", "onset_s",
    "epoch_seconds", "eligible_for_inference",
]
CURVE_COLUMNS = GROUP_KEYS + [
    "time_s", "survival", "ci_lower", "ci_upper", "n_at_risk", "n_events",
    "n_censored", "ci_method", "n_mice", "estimate_scope",
]
CIF_COLUMNS = GROUP_KEYS + [
    "destination", "time_s", "cumulative_incidence", "ci_lower", "ci_upper",
    "ci_method", "n_mice", "estimate_scope",
]
HAZARD_COLUMNS = GROUP_KEYS + [
    "age_start_s", "age_end_s", "events", "at_risk", "discrete_hazard",
    "exposure_s", "hazard_per_minute", "n_mice", "estimate_scope",
    "discrete_hazard_method",
]
SUMMARY_COLUMNS = GROUP_KEYS + [
    "n_bouts", "n_mice", "n_events", "n_censored", "median_survival_s",
    "entry_min_s", "followup_max_s", "restricted_mean_after_entry_s",
    "ci_method", "estimate_scope",
]
STATUS_COLUMNS = ["component", "analysis", "status", "reason", "n_mice", "n_bouts"]
_TOL = 1e-8


def _empty_tables() -> dict[str, pd.DataFrame]:
    return {
        "inputs": pd.DataFrame(columns=INPUT_COLUMNS),
        "curves": pd.DataFrame(columns=CURVE_COLUMNS),
        "cif": pd.DataFrame(columns=CIF_COLUMNS),
        "hazard": pd.DataFrame(columns=HAZARD_COLUMNS),
        "summaries": pd.DataFrame(columns=SUMMARY_COLUMNS),
        "status": pd.DataFrame(columns=STATUS_COLUMNS),
    }


def _destinations(state_space: str, state: str) -> list[str]:
    states = ["W", "S"] if state_space == "binary" else ["W", "NR", "R"]
    return [x for x in states if x != state]


def _entry_age(threshold: float, epoch: float, operator: str) -> float:
    """T>=30 on a 10-second grid means delayed entry just after age 20."""
    if threshold <= 0:
        return 0.0
    if operator == ">":
        return float(math.floor(threshold / epoch + _TOL) * epoch)
    return float(max(0, math.ceil(threshold / epoch - _TOL) - 1) * epoch)


def _inputs(bundle: AnalysisBundle, config: dict) -> tuple[pd.DataFrame, Counter]:
    rows: list[dict[str, Any]] = []
    excluded: Counter = Counter()
    records = {r.recording_id: r for r in bundle.recordings}
    survival_cfg = config.get("survival", {})
    threshold = float(config.get("analysis", {}).get("genuine_seconds", 30))
    operator = config.get("analysis", {}).get("genuine_operator", ">=")
    minimum_coverage = float(config.get("analysis", {}).get("min_bin_coverage", .99))
    if bundle.bouts.empty or bundle.windows.empty:
        return pd.DataFrame(columns=INPUT_COLUMNS), excluded
    for recording_id, bouts in bundle.bouts.groupby("recording_id", sort=True):
        rec = records[recording_id]
        windows = bundle.windows[bundle.windows.recording_id == recording_id]
        targets = windows[windows.window_kind == "whole"]
        bins = windows[windows.window_kind == "bin"]
        for target in targets.to_dict("records"):
            start, end = float(target["bin_start_s"]), float(target["bin_end_s"])
            # Window status describes coverage (complete/partial/no_data),
            # whereas recording QC decides eligibility for mouse aggregation.
            recording_status = rec.qc.get("status", rec.qc.get("qc_status", target.get("status")))
            whole_ok = recording_status in {"complete", "accepted_with_edge_loss"}
            for bout in bouts.to_dict("records"):
                onset = float(bout["start_s"])
                if not bool(bout["onset_known"]):
                    excluded["unknown_bout_onset"] += 1
                    continue
                if not (start - _TOL <= onset < end - _TOL):
                    excluded["onset_outside_target"] += 1
                    continue
                true_duration = float(bout["duration_s"])
                observed_exit = bool(bout["exit_known"]) and float(bout["end_s"]) < end - _TOL
                if observed_exit:
                    duration = true_duration
                    reason = "observed_exit"
                else:
                    # A boundary exactly at the target end is outside [start,end).
                    # Only score-to-next-score boundaries actually inspected are
                    # available for discrete survival, even if exposure extends farther.
                    target_age = end - onset
                    target_last = max(0.0, (math.ceil(target_age / rec.epoch_seconds - _TOL) - 1) * rec.epoch_seconds)
                    evaluable = float(bout.get("last_evaluable_age_s", 0))
                    duration = min(evaluable, target_last, true_duration)
                    if end <= float(bout["end_s"]) + _TOL:
                        reason = "target_end"
                    elif float(bout["end_s"]) >= rec.end_seconds - _TOL:
                        reason = "available_end"
                    else:
                        reason = "gap_or_unknown_state"
                cohorts: list[tuple[str, bool]] = [("whole", whole_ok)]
                if survival_cfg.get("time_resolved", True):
                    matching = bins[(bins.bin_start_s <= onset + _TOL) & (bins.bin_end_s > onset + _TOL)]
                    for window in matching.to_dict("records"):
                        nominal_coverage = window.get("nominal_bin_coverage", window.get("coverage", 0))
                        ok = whole_ok and float(nominal_coverage) >= minimum_coverage
                        cohorts.append((str(window["bin_label"]), ok))
                for mode in ("raw", "genuine_source"):
                    entry = 0.0
                    if mode == "genuine_source":
                        if bout.get("qualification") != "yes":
                            excluded["genuine_qualification_" + str(bout.get("qualification", "unknown"))] += 1
                            continue
                        entry = _entry_age(threshold, rec.epoch_seconds, operator)
                    if duration <= entry + _TOL:
                        excluded[mode + "_no_evaluable_followup_after_entry"] += 1
                        continue
                    for cohort, eligible in cohorts:
                        rows.append({
                            **{k: bout[k] for k in ["recording_id", "mouse_id", "condition", "session_id", "state_space", "state", "bout_id"]},
                            "mode": mode, "cohort": cohort, "duration_s": duration,
                            "event": int(observed_exit),
                            "destination": str(bout["exit_state"]) if observed_exit else "",
                            "entry_s": entry, "exposure_s": duration - entry,
                            "censor_reason": reason, "onset_s": onset,
                            "epoch_seconds": rec.epoch_seconds,
                            "eligible_for_inference": bool(eligible),
                        })
    return pd.DataFrame(rows, columns=INPUT_COLUMNS), excluded


def _product_limit(frame: pd.DataFrame, destinations: list[str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Kaplan--Meier and Aalen--Johansen on the same left-truncated risk sets.

    Ties: entries occur after that age's failures; observed exits precede
    confirmed event-free censoring at the same age. Unassessable terminal
    boundaries have already been moved to their last evaluable age.
    """
    entry = frame.entry_s.to_numpy(float)
    duration = frame.duration_s.to_numpy(float)
    events = frame.event.to_numpy(int)
    destination = frame.destination.to_numpy(str)
    times = np.unique(np.concatenate([entry, duration]))
    s = 1.0
    incidence = {d: 0.0 for d in destinations}
    curves, cifs = [], []
    for t in times:
        at_risk = (entry < t - _TOL) & (duration >= t - _TOL)
        y = int(at_risk.sum())
        at_time = np.isclose(duration, t, atol=_TOL, rtol=0)
        d = int((at_time & (events == 1) & at_risk).sum())
        c = int((at_time & (events == 0) & at_risk).sum())
        before = s
        if y:
            for target in destinations:
                failures = int((at_time & (events == 1) & (destination == target) & at_risk).sum())
                incidence[target] += before * failures / y
            s *= max(0.0, 1.0 - d / y)
        # At the entry baseline display new entrants in n_at_risk; at failure
        # times the actual pre-failure risk set above is retained.
        display_y = y or int(((entry <= t + _TOL) & (duration > t + _TOL)).sum())
        curves.append({"time_s": float(t), "survival": s, "n_at_risk": display_y, "n_events": d, "n_censored": c})
        for target in destinations:
            cifs.append({"time_s": float(t), "destination": target, "cumulative_incidence": incidence[target]})
    return pd.DataFrame(curves), pd.DataFrame(cifs)


def _step_at(curve: pd.DataFrame, grid: np.ndarray, column: str, initial: float) -> np.ndarray:
    times = curve.time_s.to_numpy(float)
    values = curve[column].to_numpy(float)
    index = np.searchsorted(times, grid + _TOL, side="right") - 1
    return np.where(index >= 0, values[np.maximum(index, 0)], initial)


def _bootstrap_ci(frame: pd.DataFrame, curve: pd.DataFrame, cif: pd.DataFrame,
                  destinations: list[str], samples: int, rng: np.random.Generator) -> tuple[np.ndarray, dict[str, np.ndarray]]:
    mice = np.sort(frame.mouse_id.astype(str).unique())
    blocks = {m: frame[frame.mouse_id.astype(str) == m] for m in mice}
    grid = curve.time_s.to_numpy(float)
    survival_samples = []
    cif_samples: dict[str, list[np.ndarray]] = {d: [] for d in destinations}
    for _ in range(samples):
        selected = rng.choice(mice, size=len(mice), replace=True)
        sample = pd.concat([blocks[m] for m in selected], ignore_index=True)
        sampled_curve, sampled_cif = _product_limit(sample, destinations)
        survival_samples.append(_step_at(sampled_curve, grid, "survival", 1.0))
        for target in destinations:
            target_curve = sampled_cif[sampled_cif.destination == target]
            cif_samples[target].append(_step_at(target_curve, grid, "cumulative_incidence", 0.0))
    return (
        np.quantile(np.asarray(survival_samples), [.025, .975], axis=0),
        {target: np.quantile(np.asarray(values), [.025, .975], axis=0) for target, values in cif_samples.items()},
    )


def _hazard(frame: pd.DataFrame, curve: pd.DataFrame, width: float) -> pd.DataFrame:
    rows = []
    entry = frame.entry_s.to_numpy(float)
    duration = frame.duration_s.to_numpy(float)
    event = frame.event.to_numpy(int)
    max_age = float(duration.max())
    for lo in np.arange(0.0, max_age + _TOL, width):
        hi = min(lo + width, max_age)
        if hi <= lo + _TOL:
            continue
        exposure = np.maximum(0.0, np.minimum(duration, hi) - np.maximum(entry, lo))
        if exposure.sum() <= _TOL:
            continue
        failures = (duration > lo + _TOL) & (duration <= hi + _TOL) & (event == 1)
        steps = curve[(curve.time_s > lo + _TOL) & (curve.time_s <= hi + _TOL)]
        conditional_survival = 1.0
        for step in steps.to_dict("records"):
            if step["n_at_risk"]:
                conditional_survival *= 1 - step["n_events"] / step["n_at_risk"]
        rows.append({
            "age_start_s": lo, "age_end_s": hi, "events": int(failures.sum()),
            "at_risk": int((exposure > _TOL).sum()),
            "discrete_hazard": 1 - conditional_survival,
            "exposure_s": float(exposure.sum()),
            "hazard_per_minute": float(failures.sum() / exposure.sum() * 60),
            "discrete_hazard_method": "product_limit_over_age_bin",
        })
    return pd.DataFrame(rows)


def analyze_survival(bundle: AnalysisBundle, config: dict) -> dict[str, pd.DataFrame]:
    """Return survival, competing-risk CIF and duration-dependent hazard tables."""
    tables = _empty_tables()
    cfg = config.get("survival", {})
    if not cfg.get("enabled", True):
        tables["status"] = pd.DataFrame([{"component": "survival", "analysis": "all", "status": "skipped", "reason": "disabled_in_config"}])
        return tables
    inputs, excluded = _inputs(bundle, config)
    tables["inputs"] = inputs
    statuses = [{"component": "survival", "analysis": key, "status": "excluded", "reason": key, "n_bouts": count} for key, count in sorted(excluded.items())]
    if inputs.empty:
        statuses.append({"component": "survival", "analysis": "all", "status": "skipped", "reason": "no_known_onset_bouts_with_evaluable_followup"})
        tables["status"] = pd.DataFrame(statuses)
        return tables
    eligible_inputs = inputs[inputs.eligible_for_inference.astype(bool)]
    for group_values, rejected in inputs[~inputs.eligible_for_inference.astype(bool)].groupby(GROUP_KEYS, sort=True, dropna=False):
        statuses.append({"component": "survival", "analysis": "/".join(map(str, group_values)), "status": "excluded_from_group_estimate", "reason": "recording_qc_or_bin_coverage_not_eligible", "n_mice": int(rejected.mouse_id.nunique()), "n_bouts": len(rejected)})
    if eligible_inputs.empty:
        statuses.append({"component": "survival", "analysis": "all", "status": "skipped", "reason": "no_qc_eligible_bouts_for_group_estimates"})
        tables["status"] = pd.DataFrame(statuses)
        return tables
    rng = np.random.default_rng(int(cfg.get("seed", 20261209)))
    samples = int(cfg.get("bootstrap_samples", 200))
    minimum_mice = int(cfg.get("minimum_mice_for_ci", 3))
    curve_tables, cif_tables, hazard_tables, summaries = [], [], [], []
    for group_values, frame in eligible_inputs.groupby(GROUP_KEYS, sort=True, dropna=False):
        keys = dict(zip(GROUP_KEYS, group_values))
        destinations = _destinations(str(keys["state_space"]), str(keys["state"]))
        curve, cif = _product_limit(frame, destinations)
        n_mice = int(frame.mouse_id.nunique())
        method = "unavailable_fewer_than_minimum_mice"
        curve["ci_lower"], curve["ci_upper"] = np.nan, np.nan
        cif["ci_lower"], cif["ci_upper"] = np.nan, np.nan
        if n_mice >= minimum_mice and samples >= 2:
            survival_ci, incidence_ci = _bootstrap_ci(frame, curve, cif, destinations, samples, rng)
            curve["ci_lower"], curve["ci_upper"] = survival_ci
            for target, intervals in incidence_ci.items():
                selected = cif.destination == target
                cif.loc[selected, "ci_lower"] = intervals[0]
                cif.loc[selected, "ci_upper"] = intervals[1]
            method = "mouse_cluster_percentile_bootstrap"
        elif samples < 2:
            method = "unavailable_bootstrap_samples_less_than_two"
        common = {**keys, "ci_method": method, "n_mice": n_mice, "estimate_scope": "pooled_bouts_descriptive"}
        for column, value in common.items():
            curve[column] = value
            cif[column] = value
        hazard = _hazard(frame, curve, float(cfg.get("age_bin_seconds", 30)))
        for column, value in {**keys, "n_mice": n_mice, "estimate_scope": "pooled_bouts_descriptive"}.items():
            hazard[column] = value
        curve_tables.append(curve)
        cif_tables.append(cif)
        hazard_tables.append(hazard)
        median_rows = curve[curve.survival <= .5]
        # Restricted mean *after* first delayed entry, not a full-bout mean.
        times = curve.time_s.to_numpy(float)
        rmst = float(np.sum(np.diff(times) * curve.survival.to_numpy(float)[:-1])) if len(times) > 1 else 0.0
        summaries.append({
            **common, "n_bouts": len(frame), "n_events": int(frame.event.sum()),
            "n_censored": int((frame.event == 0).sum()),
            "median_survival_s": float(median_rows.iloc[0].time_s) if not median_rows.empty else np.nan,
            "entry_min_s": float(frame.entry_s.min()), "followup_max_s": float(frame.duration_s.max()),
            "restricted_mean_after_entry_s": rmst,
        })
        statuses.append({"component": "survival", "analysis": "/".join(map(str, group_values)), "status": "estimated_descriptive", "reason": method, "n_mice": n_mice, "n_bouts": len(frame)})
    tables["curves"] = pd.concat(curve_tables, ignore_index=True).reindex(columns=CURVE_COLUMNS)
    tables["cif"] = pd.concat(cif_tables, ignore_index=True).reindex(columns=CIF_COLUMNS)
    tables["hazard"] = pd.concat(hazard_tables, ignore_index=True).reindex(columns=HAZARD_COLUMNS)
    tables["summaries"] = pd.DataFrame(summaries).reindex(columns=SUMMARY_COLUMNS)
    tables["status"] = pd.DataFrame(statuses)
    return tables
