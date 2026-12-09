"""Optional, explicit-event-aligned conditional sleep-state probabilities.

For a declared event onset and lag ``d=events.bin_seconds``, a trial at relative
point ``t`` samples source state at ``onset+t-d`` and destination state at
``onset+t``.  States are right-continuous over their observed epoch intervals.
The denominator includes self-transitions and only continuously observed,
valid source/destination pairs.  Missing epochs, UNKNOWN intervals and recording
edges are never padded or bridged.  This is a specified fixed-lag probability,
not a promise to reproduce every published transition-probability method.

Probabilities first pool trials within each mouse/condition, then summarize
mice with equal weight. Overlapping trial windows are flagged and all event
outputs are descriptive; no trial-level significance test is performed. Event
analysis uses the full available recording, independently of the main analysis
window. A filename containing ``stim`` does not establish event onsets.
"""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pandas as pd

from .models import AnalysisBundle, Recording

STATES = ("W", "NR", "R")
TRIAL_COLUMNS = [
    "recording_id", "mouse_id", "condition", "session_id", "event_id",
    "onset_seconds", "onset_local", "duration_seconds", "overlap_trial",
    "state_space", "relative_time_s", "bin_start_s", "bin_end_s", "lag_seconds",
    "source_time_s", "target_time_s", "source", "target", "valid_pair",
    "invalid_reason", "qc_status", "group_eligible", "descriptive",
]
PROBABILITY_COLUMNS = [
    "mouse_id", "condition", "state_space", "relative_time_s", "bin_start_s",
    "bin_end_s", "lag_seconds", "source", "target", "transition",
    "transition_count", "valid_source_pairs", "probability", "n_trials",
    "n_invalid_pairs", "n_overlapping_trials", "n_recordings", "descriptive",
]
GROUP_COLUMNS = [
    "condition", "state_space", "relative_time_s", "bin_start_s", "bin_end_s",
    "lag_seconds", "source", "target", "transition", "mean_probability",
    "sem_probability", "n_mice", "total_transition_count", "total_valid_source_pairs",
    "n_overlapping_trials", "descriptive",
]
STATUS_COLUMNS = [
    "component", "status", "reason", "recording_id", "event_id", "n_trials",
    "n_valid_pairs", "n_invalid_pairs", "overlap_trial", "descriptive",
]


def _empty_tables(status: str, reason: str) -> dict[str, pd.DataFrame]:
    return {
        "trials": pd.DataFrame(columns=TRIAL_COLUMNS),
        "probabilities": pd.DataFrame(columns=PROBABILITY_COLUMNS),
        "group_summary": pd.DataFrame(columns=GROUP_COLUMNS),
        "status": pd.DataFrame([{
            "component": "events", "status": status, "reason": reason,
            "descriptive": True,
        }], columns=STATUS_COLUMNS),
    }


def _number(value: str, name: str, row: int, *, optional: bool = False) -> float | None:
    if not value and optional:
        return None
    try:
        result = float(value)
    except (ValueError, TypeError) as exc:
        raise ValueError(f"Events row {row}: {name} must be numeric") from exc
    if not math.isfinite(result):
        raise ValueError(f"Events row {row}: {name} must be finite")
    return result


def _match_recording(row: dict, recordings: list[Recording], config: dict, row_number: int) -> Recording:
    aliases = config.get("input", {}).get("mouse_id_aliases", {})
    mouse = aliases.get(row.get("mouse_id", ""), row.get("mouse_id", ""))
    condition = row.get("condition", "")
    if config.get("input", {}).get("condition_case", "lower") == "lower":
        condition = condition.lower()
    recording_id = row.get("recording_id", "")
    session = row.get("session_id", "")
    if recording_id:
        candidates = [r for r in recordings if r.recording_id == recording_id]
    else:
        if not mouse or not condition:
            raise ValueError(f"Events row {row_number}: supply recording_id or mouse_id and condition")
        candidates = [r for r in recordings if r.mouse_id == mouse and r.condition == condition]
    if mouse:
        candidates = [r for r in candidates if r.mouse_id == mouse]
    if condition:
        candidates = [r for r in candidates if r.condition == condition]
    if session:
        candidates = [r for r in candidates if r.session_id == session]
    if not candidates:
        raise ValueError(f"Events row {row_number}: no matching input recording")
    if len(candidates) != 1:
        raise ValueError(f"Events row {row_number}: recording is ambiguous; supply recording_id or session_id")
    return candidates[0]


def _read_events(bundle: AnalysisBundle, config: dict, path: Path) -> list[dict]:
    if not path.is_file():
        raise ValueError(f"Events file does not exist: {path}")
    separator = "\t" if path.suffix.lower() in {".tsv", ".txt"} else ","
    try:
        frame = pd.read_csv(path, sep=separator, dtype=str, keep_default_na=False, encoding="utf-8-sig")
    except (pd.errors.ParserError, pd.errors.EmptyDataError) as exc:
        raise ValueError(f"Could not read event CSV/TSV: {path}: {exc}") from exc
    frame.columns = [str(c).strip() for c in frame.columns]
    if len(set(frame.columns)) != len(frame.columns):
        raise ValueError("Events file has duplicate column names")
    if not ({"onset_seconds", "onset_local"} & set(frame.columns)):
        raise ValueError("Events file needs onset_seconds or onset_local")
    events: list[dict] = []
    seen_ids: set[tuple] = set()
    seen_onsets: set[tuple] = set()
    timezone = config.get("time", {}).get("timezone", "Asia/Seoul")
    for position, raw in enumerate(frame.to_dict("records"), 2):
        row = {str(k): str(v).strip() for k, v in raw.items()}
        rec = _match_recording(row, bundle.recordings, config, position)
        seconds = _number(row.get("onset_seconds", ""), "onset_seconds", position, optional=True)
        local_text = row.get("onset_local", "")
        local_seconds = None
        if local_text:
            try:
                local = pd.Timestamp(local_text)
                if pd.isna(local):
                    raise ValueError("missing timestamp")
                if local.tzinfo is None:
                    local = local.tz_localize(timezone, ambiguous="raise", nonexistent="raise")
                local_seconds = float((local - rec.start).total_seconds())
            except Exception as exc:
                raise ValueError(f"Events row {position}: invalid onset_local {local_text!r}") from exc
        if seconds is None:
            seconds = local_seconds
        elif local_seconds is not None and not math.isclose(seconds, local_seconds, abs_tol=1e-3):
            raise ValueError(f"Events row {position}: onset_seconds and onset_local disagree")
        if seconds is None:
            raise ValueError(f"Events row {position}: event onset is missing")
        duration = _number(row.get("duration_seconds", ""), "duration_seconds", position, optional=True)
        if duration is not None and duration < 0:
            raise ValueError(f"Events row {position}: duration_seconds cannot be negative")
        event_id = row.get("event_id", "") or f"event_{position - 1:06d}"
        identity = (rec.recording_id, event_id)
        onset_identity = (rec.recording_id, round(seconds, 6))
        if identity in seen_ids:
            raise ValueError(f"Events row {position}: duplicate event_id in recording {rec.recording_id}")
        if onset_identity in seen_onsets:
            raise ValueError(f"Events row {position}: duplicate onset in recording {rec.recording_id}")
        seen_ids.add(identity)
        seen_onsets.add(onset_identity)
        events.append({
            "recording": rec, "event_id": event_id, "onset_seconds": seconds,
            "onset_local": (rec.start + pd.to_timedelta(seconds, unit="s")).isoformat(),
            "duration_seconds": duration, "overlap_trial": False,
        })
    pre = float(config.get("events", {}).get("pre_seconds", 120))
    post = float(config.get("events", {}).get("post_seconds", 300))
    lag = float(config.get("events", {}).get("bin_seconds", 10))
    # Include the leading source lag in observation reuse. Inclusive endpoint
    # samples can share observations even where requested windows only touch.
    # Adjacent equal-width windows flag every member of an overlap component.
    for rec_id in {e["recording"].recording_id for e in events}:
        selected = sorted((e for e in events if e["recording"].recording_id == rec_id),
                          key=lambda e: e["onset_seconds"])
        for first, second in zip(selected, selected[1:]):
            if first["onset_seconds"] + post >= second["onset_seconds"] - pre - lag:
                first["overlap_trial"] = second["overlap_trial"] = True
    return events


def _epoch_arrays(recording: Recording) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    epochs = recording.epochs
    if epochs.empty:
        return np.array([]), np.array([]), np.array([], dtype=object)
    selected = epochs.loc[epochs["end_s"] > epochs["start_s"]].sort_values("start_s")
    return (selected["start_s"].to_numpy(dtype=float), selected["end_s"].to_numpy(dtype=float),
            selected["state"].to_numpy(dtype=object))


def _lookup_pair(arrays: tuple[np.ndarray, np.ndarray, np.ndarray], source_t: float,
                 target_t: float) -> tuple[str | None, str | None, str]:
    starts, ends, states = arrays
    first = int(np.searchsorted(starts, source_t, side="right") - 1)
    last = int(np.searchsorted(starts, target_t, side="right") - 1)
    source = None
    target = None
    if first >= 0 and source_t < ends[first]:
        source = str(states[first])
    if last >= 0 and target_t < ends[last]:
        target = str(states[last])
    if source is None or target is None:
        return source, target, "outside_observed_epoch"
    if source not in STATES or target not in STATES:
        return source, target, "unknown_endpoint"
    if any(state not in STATES for state in states[first:last + 1]):
        return source, target, "unknown_interval"
    if last > first and np.any(np.abs(starts[first + 1:last + 1] - ends[first:last]) > 1e-6):
        return source, target, "recording_gap"
    return source, target, ""


def analyze_events(bundle: AnalysisBundle, cfg: dict) -> dict[str, pd.DataFrame]:
    """Return trial, mouse-probability, group-mean and status event tables.

    Input CSV/TSV requires either ``recording_id`` or unambiguous
    ``mouse_id,condition[,session_id]`` and an explicit ``onset_seconds`` relative
    to ``Recording.start`` or ``onset_local`` timestamp. Optional columns are
    ``event_id,duration_seconds``. If both onset forms exist, they must agree.
    Sampling points are multiples of the lag anchored to onset=0, within the
    inclusive requested ``[-pre_seconds, post_seconds]`` range. The source point
    for its first sample may therefore precede the requested range by one lag.
    All stage pairs are retained, including self pairs and zero-denominator NA.
    """
    options = cfg.get("events", {})
    if not options.get("path"):
        return _empty_tables("disabled", "No events.path configured; explicit event onsets are required")
    events = _read_events(bundle, cfg, Path(options["path"]).expanduser())
    if not events:
        return _empty_tables("no_events", "Event table contains no event rows")
    lag = float(options.get("bin_seconds", 10))
    pre = float(options.get("pre_seconds", 120))
    post = float(options.get("post_seconds", 300))
    if lag <= 0 or pre < 0 or post <= 0 or not all(map(math.isfinite, (lag, pre, post))):
        raise ValueError("Event lag/post must be positive, pre nonnegative, and all finite")
    steps = np.arange(-math.floor(pre / lag + 1e-10), math.floor(post / lag + 1e-10) + 1)
    times = steps.astype(float) * lag
    arrays = {r.recording_id: _epoch_arrays(r) for r in bundle.recordings}
    rows: list[dict] = []
    status_rows: list[dict] = []
    for event in events:
        rec = event["recording"]
        qc_status = rec.qc.get("qc_status", rec.qc.get("status", "complete"))
        eligible = bool(rec.qc.get("group_eligible", qc_status in {"complete", "accepted_with_edge_loss"}))
        valid_count = 0
        for t in times:
            source_t = round(event["onset_seconds"] + float(t) - lag, 9)
            target_t = round(event["onset_seconds"] + float(t), 9)
            source, target, reason = _lookup_pair(arrays[rec.recording_id], source_t, target_t)
            valid_count += not bool(reason)
            rows.append({
                "recording_id": rec.recording_id, "mouse_id": rec.mouse_id,
                "condition": rec.condition, "session_id": rec.session_id,
                **{k: event[k] for k in ("event_id", "onset_seconds", "onset_local", "duration_seconds", "overlap_trial")},
                "state_space": "stage", "relative_time_s": float(t), "bin_start_s": float(t) - lag,
                "bin_end_s": float(t), "lag_seconds": lag, "source_time_s": source_t,
                "target_time_s": target_t, "source": source, "target": target,
                "valid_pair": not bool(reason), "invalid_reason": reason,
                "qc_status": qc_status, "group_eligible": eligible, "descriptive": True,
            })
        reason_parts = []
        if event["overlap_trial"]:
            reason_parts.append("Overlapping event windows reuse recording observations")
        if not eligible:
            reason_parts.append("Recording QC excludes event from mouse/group summaries")
        if valid_count < len(times):
            reason_parts.append("Unavailable or unknown pairs retained as missing without padding")
        status_rows.append({
            "component": "event", "status": "descriptive" if valid_count else "no_evaluable_pairs",
            "reason": "; ".join(reason_parts) or "Explicit onset; fixed-lag conditional probability",
            "recording_id": rec.recording_id, "event_id": event["event_id"], "n_trials": len(times),
            "n_valid_pairs": valid_count, "n_invalid_pairs": len(times) - valid_count,
            "overlap_trial": event["overlap_trial"], "descriptive": True,
        })
    trials = pd.DataFrame(rows, columns=TRIAL_COLUMNS)
    probability_rows = []
    eligible_trials = trials.loc[trials["group_eligible"]]
    keys = ["mouse_id", "condition", "state_space", "relative_time_s"]
    for key, subset in eligible_trials.groupby(keys, sort=True, dropna=False):
        valid = subset.loc[subset["valid_pair"]]
        for source in STATES:
            denominator = int((valid["source"] == source).sum())
            for target in STATES:
                numerator = int(((valid["source"] == source) & (valid["target"] == target)).sum())
                probability_rows.append({
                    **dict(zip(keys, key)), "bin_start_s": key[-1] - lag, "bin_end_s": key[-1],
                    "lag_seconds": lag, "source": source, "target": target,
                    "transition": f"{source}_to_{target}", "transition_count": numerator,
                    "valid_source_pairs": denominator,
                    "probability": numerator / denominator if denominator else np.nan,
                    "n_trials": len(subset), "n_invalid_pairs": len(subset) - len(valid),
                    "n_overlapping_trials": int(subset["overlap_trial"].sum()),
                    "n_recordings": subset["recording_id"].nunique(), "descriptive": True,
                })
    probabilities = pd.DataFrame(probability_rows, columns=PROBABILITY_COLUMNS)
    group_rows = []
    group_keys = ["condition", "state_space", "relative_time_s", "source", "target", "transition"]
    for key, subset in probabilities.groupby(group_keys, sort=True, dropna=False):
        values = subset["probability"].dropna().to_numpy(dtype=float)
        group_rows.append({
            **dict(zip(group_keys, key)), "bin_start_s": key[2] - lag, "bin_end_s": key[2],
            "lag_seconds": lag, "mean_probability": float(np.mean(values)) if len(values) else np.nan,
            "sem_probability": float(np.std(values, ddof=1) / np.sqrt(len(values))) if len(values) > 1 else np.nan,
            "n_mice": len(values), "total_transition_count": int(subset["transition_count"].sum()),
            "total_valid_source_pairs": int(subset["valid_source_pairs"].sum()),
            "n_overlapping_trials": int(subset["n_overlapping_trials"].sum()), "descriptive": True,
        })
    group_summary = pd.DataFrame(group_rows, columns=GROUP_COLUMNS)
    return {"trials": trials, "probabilities": probabilities, "group_summary": group_summary,
            "status": pd.DataFrame(status_rows, columns=STATUS_COLUMNS)}


def _prism_tables(tables: dict[str, pd.DataFrame]) -> dict[str, pd.DataFrame]:
    readme = pd.DataFrame([
        ("Method", "Fixed lag d; source at onset+t-d and target at onset+t. State intervals are [start,end). Self-transitions included."),
        ("Input", "Explicit events only; a filename containing stim is insufficient. Full recording is used, independently of main target window."),
        ("Sampling", "X is an onset-anchored point t in seconds; bin_start=t-d and bin_end=t. Requested end points are inclusive sample points."),
        ("Independent unit", "Mouse. Trials are pooled within mouse/condition; group mean and SEM weight mice equally. No trial-level test is performed."),
        ("Missing", "Blank=zero valid source pairs or unavailable data; zero=observed valid pairs with zero transitions. Missing/UNKNOWN intervals are never bridged."),
        ("Overlap", "Overlapping event windows reuse observations, are flagged, and remain descriptive. Group SEM describes mouse variability, not trial independence."),
        ("QC", "All trials are retained. Recording QC group_eligible controls inclusion in mouse/group summaries."),
        ("Prism import", "XY sheets: first column is X seconds; remaining condition|mouse columns are Y replicate values. Use mouse values, not trials, as replicates."),
    ], columns=["item", "definition"])
    result = {"README": readme, "mouse_probabilities": tables["probabilities"],
              "group_mean_SEM": tables["group_summary"], "status": tables["status"]}
    probabilities = tables["probabilities"]
    if not probabilities.empty:
        for transition, subset in probabilities.groupby("transition", sort=False):
            wide = subset.pivot(index="relative_time_s", columns=["condition", "mouse_id"], values="probability")
            wide.columns = [f"{condition}|{mouse}" for condition, mouse in wide.columns]
            result[f"XY_{transition}"] = wide.reset_index().sort_values("relative_time_s")
    return result


def _event_figures(tables: dict[str, pd.DataFrame], cfg: dict, output_dir: Path) -> list[dict]:
    summary = tables["group_summary"]
    if summary.empty or summary["mean_probability"].notna().sum() == 0:
        return []
    import matplotlib.pyplot as plt
    from .plotting import _font_and_style

    _font_and_style(cfg, output_dir)
    conditions = list(dict.fromkeys(summary["condition"].astype(str)))
    palette = plt.get_cmap("tab10")
    fig, axes = plt.subplots(3, 3, figsize=(10.2, 8.0), sharex=True, sharey=True)
    lag = float(cfg.get("events", {}).get("bin_seconds", 10))
    for i, source in enumerate(STATES):
        for j, target in enumerate(STATES):
            ax = axes[i, j]
            panel = summary.loc[(summary["source"] == source) & (summary["target"] == target)]
            for c, condition in enumerate(conditions):
                curve = panel.loc[panel["condition"] == condition].sort_values("relative_time_s")
                x = curve["relative_time_s"].to_numpy(dtype=float)
                y = curve["mean_probability"].to_numpy(dtype=float)
                error = curve["sem_probability"].to_numpy(dtype=float)
                color = palette(c % 10)
                ax.plot(x, y, color=color, linewidth=1.6, label=condition)
                has_error = np.isfinite(error) & np.isfinite(y)
                ax.fill_between(x, np.maximum(0, y - error), np.minimum(1, y + error),
                                where=has_error, color=color, alpha=.16, linewidth=0)
            ax.axvline(0, color="#777777", linewidth=.9, linestyle="--")
            ax.set_title(f"{source} → {target}")
            ax.set_ylim(0, 1.02)
            ax.set_yticks([0, .5, 1])
            ax.spines[["top", "right"]].set_visible(False)
            if i == 2:
                ax.set_xlabel("Time from event onset (s)")
            if j == 0:
                ax.set_ylabel("Conditional probability")
    axes[0, 0].legend(loc="best")
    overlap = bool(tables["trials"]["overlap_trial"].any())
    caption = f"Mouse mean ± SEM; lag {lag:g} s; descriptive"
    if overlap:
        caption += "; overlapping trials flagged"
    fig.suptitle("Event-aligned state probabilities", fontsize=12)
    fig.text(.5, .012, caption, ha="center", fontsize=8)
    fig.tight_layout(rect=(0, .035, 1, .965))
    stem = output_dir / "figures" / "events" / "event_aligned_probabilities"
    stem.parent.mkdir(parents=True, exist_ok=True)
    paths = []
    for suffix in cfg.get("output", {}).get("formats", ["png", "pdf", "svg"]):
        path = stem.with_suffix("." + suffix)
        fig.savefig(path, dpi=cfg.get("output", {}).get("dpi", 300), bbox_inches="tight")
        paths.append(path.relative_to(output_dir).as_posix())
    plt.close(fig)
    if not paths:
        return []
    preferred = next((p for p in paths if p.endswith(".png")),
                     next((p for p in paths if p.endswith(".svg")), paths[0]))
    return [{"path": preferred, "title": "Event-aligned probabilities (mouse mean ± SEM; descriptive)",
             "category": "events", "formats": paths}]


def write_event_outputs(tables: dict[str, pd.DataFrame], cfg: dict,
                        output_dir: Path) -> tuple[dict[str, Path], list[dict]]:
    """Write auditable optional event TSVs, Prism XY workbook and nine-panel plot.

    Disabled event analysis writes its status TSV only. With configured events,
    all trial data, per-mouse values and group summaries remain separately
    available; Prism receives mouse replicate XY columns, never pooled trials.
    """
    output_dir = Path(output_dir)
    data_dir = output_dir / "data"
    data_dir.mkdir(parents=True, exist_ok=True)
    artifacts: dict[str, Path] = {}
    status = tables.get("status", pd.DataFrame())
    status_path = data_dir / "events_status.tsv"
    status.to_csv(status_path, sep="\t", index=False, na_rep="")
    artifacts["events_status"] = status_path
    if not cfg.get("events", {}).get("path"):
        return artifacts, []
    for key in ("trials", "probabilities", "group_summary"):
        path = data_dir / f"events_{key}.tsv"
        tables[key].to_csv(path, sep="\t", index=False, na_rep="")
        artifacts[f"events_{key}"] = path
    from .export import _write_workbook
    workbook = output_dir / "prism" / "event_aligned.xlsx"
    _write_workbook(workbook, _prism_tables(tables), {
        "mouse_probabilities": "Trial-pooled probability within each mouse/condition; independent-mouse replicate values.",
        "group_mean_SEM": "Equal-weight mouse mean and SEM. Descriptive; overlapping trials flagged.",
        "status": "Event matching, missing-pair and overlap status.",
    })
    artifacts["events_prism"] = workbook
    figures = _event_figures(tables, cfg, output_dir) if cfg.get("output", {}).get("figures", True) else []
    return artifacts, figures
