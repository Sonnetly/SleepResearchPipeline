"""Auditable tables and GraphPad Prism-friendly workbooks.

The workbooks contain individual-mouse values, not only group summaries.
Inference remains the responsibility of the statistics module; ordinary Prism
KM cannot reproduce mouse-cluster uncertainty, delayed entry, or CIF estimates.
"""
from __future__ import annotations

import json
import re
from datetime import date, datetime
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from openpyxl.styles import Font, PatternFill
from openpyxl.utils import get_column_letter

from .models import AnalysisBundle

ELIGIBLE_QC = {"complete", "accepted_with_edge_loss"}
MODE_NAMES = {"raw": "raw", "genuine_source": "gsource", "genuine_both": "gboth"}
VALUE_COLUMNS = [
    "transition_count", "accepted_transition_count", "unknown_transition_count",
    "source_time_rate_per_hour", "source_rate_lower", "source_rate_upper",
    "recording_frequency_per_hour", "epoch_transition_probability",
    "exit_destination_fraction", "source_exit_count",
]


def clean_frame(frame: pd.DataFrame | None) -> pd.DataFrame:
    """Make datetimes and structured cells portable to TSV and Excel."""
    if frame is None:
        return pd.DataFrame()
    out = frame.copy()
    for col in out.columns:
        if pd.api.types.is_datetime64_any_dtype(out[col]):
            out[col] = out[col].map(lambda v: v.isoformat() if pd.notna(v) else None)
        elif out[col].dtype == object:
            def portable(v: Any) -> Any:
                if isinstance(v, (pd.Timestamp, np.datetime64, datetime, date)):
                    return pd.Timestamp(v).isoformat()
                if isinstance(v, Path):
                    return str(v)
                if isinstance(v, (dict, list, tuple, set)):
                    return json.dumps(list(v) if isinstance(v, set) else v, ensure_ascii=False, default=str)
                return v
            out[col] = out[col].map(portable)
    return out.replace([np.inf, -np.inf], np.nan)


def _excel_safe(frame: pd.DataFrame) -> pd.DataFrame:
    out = clean_frame(frame)
    for col in out.select_dtypes(include=["object", "string"]).columns:
        out[col] = out[col].map(
            lambda v: "'" + v if isinstance(v, str) and v.startswith(("=", "+", "-", "@")) else v
        )
    return out


def _write_workbook(path: Path, tables: dict[str, pd.DataFrame], descriptions: dict[str, str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    names: set[str] = set()
    index_rows: list[dict] = []
    with pd.ExcelWriter(path, engine="openpyxl") as writer:
        for label, raw in tables.items():
            frame = _excel_safe(raw)
            # Excel's 1,048,576 rows include its header. Large data remain
            # available in complete TSVs and are split rather than truncated.
            chunks = max(1, (len(frame) + 1_048_574) // 1_048_575)
            for chunk in range(chunks):
                desired = label if chunks == 1 else f"{label}_{chunk + 1}"
                stem = re.sub(r"[\\/*?:\[\]]", "_", str(desired))[:31] or "Table"
                name = stem
                suffix = 1
                while name.casefold() in names:
                    suffix += 1
                    name = f"{stem[:26]}_{suffix}"
                names.add(name.casefold())
                piece = frame.iloc[chunk * 1_048_575:(chunk + 1) * 1_048_575]
                piece.to_excel(writer, sheet_name=name, index=False, na_rep="", freeze_panes=(1, 1))
                ws = writer.sheets[name]
                ws.auto_filter.ref = ws.dimensions
                for cell in ws[1]:
                    cell.font = Font(name="Arial", bold=True, color="FFFFFF")
                    cell.fill = PatternFill("solid", fgColor="344C65")
                for i, column in enumerate(piece.columns, 1):
                    sample = piece[column].head(100).astype(str)
                    width = min(48, max(12, len(str(column)) + 2, sample.map(len).max() + 2 if len(sample) else 12))
                    ws.column_dimensions[get_column_letter(i)].width = float(width)
                index_rows.append({"sheet": name, "table": label, "rows": len(piece),
                                   "description": (descriptions or {}).get(label, "")})
        pd.DataFrame(index_rows).to_excel(writer, sheet_name="Sheet_index", index=False)


def _write_prism_workbook(path: Path, plots: dict[str, pd.DataFrame],
                          supporting: dict[str, pd.DataFrame]) -> None:
    """Stack named, copyable tables on one worksheet, graphing tables first."""
    path.parent.mkdir(parents=True, exist_ok=True)
    max_rows, max_columns = 1_048_576, 16_384
    chunk_size = max_rows - 2
    row = column = used_columns = 0
    with pd.ExcelWriter(path, engine="openpyxl") as writer:
        sheet = writer.book.create_sheet("Prism")
        for label, raw in (plots | supporting).items():
            frame = _excel_safe(raw)
            # Reserve a title and a header. Continue oversized tables in the
            # next free columns of the same sheet, repeating both labels.
            for offset in range(0, max(1, len(frame)), chunk_size):
                piece = frame.iloc[offset:offset + chunk_size]
                if row + 2 + len(piece) > max_rows:
                    row, column = 0, used_columns + 1
                used_columns = max(used_columns, column + max(1, len(piece.columns)))
                if used_columns > max_columns:
                    raise ValueError(f"{path.name}: tables exceed Excel's single-sheet capacity")
                title = sheet.cell(row + 1, column + 1, label)
                title.font = Font(name="Arial", bold=True, color="344C65")
                piece.to_excel(writer, sheet_name="Prism", index=False, na_rep="",
                               startrow=row + 1, startcol=column)
                for index, header in enumerate(piece.columns, column + 1):
                    if isinstance(header, str):
                        sheet.cell(row + 2, index).data_type = "s"
                    dimension = sheet.column_dimensions[get_column_letter(index)]
                    dimension.width = max(dimension.width, min(48, len(str(header)) + 3))
                row += len(piece) + 3


def _redundant_phase_labels(windows: pd.DataFrame) -> set[str]:
    """Only collapse phases that cover the whole target in every recording."""
    if windows.empty:
        return set()
    bounds = ["bin_start_s", "bin_end_s"]
    indexed = windows.set_index("recording_id").sort_index()
    whole = indexed.loc[indexed.window_kind.eq("whole"), bounds]
    phases = indexed.loc[indexed.window_kind.isin(["light", "dark"])]
    return {label for label, group in phases.groupby("bin_label")
            if group[bounds].equals(whole)}


def _readme(config: dict, topic: str) -> pd.DataFrame:
    threshold = config.get("analysis", {}).get("genuine_seconds", 30)
    operator = config.get("analysis", {}).get("genuine_operator", ">=")
    return pd.DataFrame([
        ("Topic", topic),
        ("Modes", f"raw=all observed transitions; genuine_source=source bout {operator}{threshold}s; genuine_both=both adjacent bouts qualify. Short bouts are never bridged."),
        ("Independent unit", "Mouse. Graphing tables average session-level values within mouse/condition before grouping. Session-level values are preserved separately."),
        ("Source-time rate", "Transitions per observed source-state hour. Qualified-source exposure includes the complete observed duration, not only time after the threshold."),
        ("Recording frequency", "Transitions per valid recording/window hour; the recording-time denominator is the same in all three modes."),
        ("Epoch probability", "Eligible source-next pair denominator includes self-transitions; epoch duration is in Input_QC. Both-qualified target-short/unknown categories may leave a row sum below one."),
        ("Missing versus zero", "Blank=not observed/not estimable/unknown eligibility. Numeric zero=observed zero. Do not replace blanks by zero."),
        ("QC", "Graphing tables include complete and accepted_with_edge_loss recordings. Bin tables additionally apply min_bin_coverage. All recording values remain in data TSVs."),
        ("Both-qualified uncertainty", "An unknown target qualification makes the primary count/rate missing. Identification lower/upper bounds are not confidence intervals."),
        ("Survival", "Pooled-bout estimates are descriptive. Where available, uncertainty resamples mice. Conditional/delayed-entry survival and competing-risk CIF are supplied as XY curves."),
        ("Survival XY coordinates", "XY tables repeat event-time X values to preserve vertical steps when connected by straight lines. Long curve tables contain original distinct evaluation times. Curves are not extrapolated beyond a condition's follow-up."),
        ("Prism survival import", "Duration/event long tables use event=1 (exit), event=0 (censored). Mark censoring using the installed Prism version's workflow. No unverified +/* censor syntax is asserted."),
        ("Group statistics", "Use the Python comparison results for paired/repeated-mouse inference. A standard Prism KM recalculation does not reproduce clustered uncertainty or competing-risk CIF."),
        ("Time columns", "Time-course X is the nominal full-grid bin center in hours on the selected basis. Actual target-clipped zt_start/zt_end and nominal_bin_coverage remain in recording-level tables. Bins and analysis target are half-open [start,end)."),
    ], columns=["item", "definition"])


def eligible_metrics(bundle: AnalysisBundle, config: dict, *, bins: bool = False) -> pd.DataFrame:
    """Return values eligible for group summaries, preserving all raw tables."""
    frame = bundle.metrics.copy()
    if frame.empty:
        return frame
    if "qc_status" in frame:
        frame = frame[frame.qc_status.isin(ELIGIBLE_QC)]
    if "epoch_seconds" not in frame:
        lookup = {r.recording_id: r.epoch_seconds for r in bundle.recordings}
        frame["epoch_seconds"] = frame.recording_id.map(lookup)
    if bins:
        frame = frame[frame.window_kind.eq("bin")]
        if "group_eligible" in frame:
            # Core checks the nominal, full-grid bin denominator. A 2-second
            # fragment must not qualify merely because its target fragment is
            # completely observed.
            frame = frame[frame.group_eligible.fillna(False).eq(True)]
        else:
            coverage = "nominal_bin_coverage" if "nominal_bin_coverage" in frame else "coverage"
            if coverage in frame:
                frame = frame[frame[coverage].ge(config.get("analysis", {}).get("min_bin_coverage", .99))]
    return frame


def per_mouse_metrics(bundle: AnalysisBundle, config: dict) -> pd.DataFrame:
    frame = eligible_metrics(bundle, config)
    if frame.empty:
        return pd.DataFrame()
    key_candidates = ["mouse_id", "condition", "mode", "window_kind", "bin_index", "bin_label", "transition", "source", "target", "state_space"]
    keys = [c for c in key_candidates if c in frame]
    numeric = [c for c in VALUE_COLUMNS + ["source_seconds", "valid_seconds", "coverage", "nominal_bin_coverage", "zt_start", "zt_end", "nominal_zt_start", "nominal_zt_end"] if c in frame]
    grouped = frame.groupby(keys, dropna=False, observed=True)
    out = grouped[numeric].mean().reset_index()
    out["n_sessions"] = grouped.size().to_numpy()
    if "group_eligible" in frame:
        out["group_eligible"] = grouped.group_eligible.all().to_numpy()
    for value in numeric:
        if value in VALUE_COLUMNS:
            out[f"n_valid_sessions_{value}"] = grouped[value].count().to_numpy()
    if "epoch_seconds" in frame:
        lags = grouped.epoch_seconds.nunique()
        mixed = lags.to_numpy() > 1
        if "epoch_transition_probability" in out:
            out.loc[mixed, "epoch_transition_probability"] = np.nan
        out["epoch_probability_status"] = np.where(mixed, "mixed_lags_not_aggregated", "single_lag")
    out["aggregation"] = "equal_weight_mean_of_session_values_within_mouse"
    return out


def _pivot_mouse(frame: pd.DataFrame, value: str) -> pd.DataFrame:
    if frame.empty or value not in frame:
        return pd.DataFrame({"note": ["No eligible mouse values for this table."]})
    return frame.pivot_table(index="mouse_id", columns="condition", values=value, aggfunc="mean", dropna=False).reset_index().rename_axis(columns=None)


def bin_coordinates(frame: pd.DataFrame, bundle: AnalysisBundle, config: dict) -> pd.DataFrame:
    """Use full-grid bin centers, while retaining target-clipped coordinates."""
    frame = frame.copy()
    if config.get("analysis", {}).get("bin_basis", "zt") == "zt":
        preferred = ("nominal_zt_start", "nominal_zt_end")
        fallback = ("zt_start", "zt_end")
        divisor = 2
    else:
        preferred = ("nominal_bin_start_s", "nominal_bin_end_s")
        fallback = ("bin_start_s", "bin_end_s")
        divisor = 7200
    missing = [c for c in (*preferred, *fallback) if c not in frame and c in bundle.windows]
    if missing:
        frame = frame.merge(bundle.windows[["recording_id", "window_id"] + missing], on=["recording_id", "window_id"], how="left")
    columns = preferred if all(c in frame for c in preferred) else fallback
    frame["time_hours"] = (frame[columns[0]] + frame[columns[1]]) / divisor
    return frame


def _timecourse(frame: pd.DataFrame, bundle: AnalysisBundle, config: dict, value: str) -> pd.DataFrame:
    if frame.empty or value not in frame:
        return pd.DataFrame({"note": ["No eligible bin values."]})
    frame = bin_coordinates(frame, bundle, config)
    # Align by bin index, not imperfect floating-point phase. Repeated sessions
    # are averaged within mouse before those mouse replicates are exported.
    aggregate = frame.groupby(["bin_index", "mouse_id", "condition"], dropna=False, observed=True).agg(
        value=(value, "mean"), time_hours=("time_hours", "mean")
    ).reset_index()
    aggregate["replicate"] = aggregate.condition.astype(str) + " | " + aggregate.mouse_id.astype(str)
    table = aggregate.pivot_table(index="bin_index", columns="replicate", values="value", aggfunc="mean", dropna=False)
    x = aggregate.groupby("bin_index").time_hours.mean()
    table.insert(0, "time_hours", x)
    return table.reset_index().rename_axis(columns=None)


def _curve_xy(frame: pd.DataFrame, estimate: str) -> pd.DataFrame:
    if frame.empty or estimate not in frame:
        return pd.DataFrame()
    keep = [c for c in ["ci_lower", "ci_upper"] if c in frame]
    grid = np.sort(frame.time_s.dropna().unique())
    series = {}
    for cond, part in frame.groupby("condition", observed=True):
        part = part[["time_s", estimate] + keep].drop_duplicates("time_s").sort_values("time_s")
        if part.empty:
            continue
        aligned = part.set_index("time_s").reindex(grid).ffill()
        aligned.loc[grid > part.time_s.max(), :] = np.nan
        series[str(cond)] = (aligned, float(part.time_s.max()))
    rows = []
    for i, time in enumerate(grid):
        for previous in ([False] if i == 0 else [True, False]):
            row = {"time_s": time}
            for cond, (values, last_time) in series.items():
                for column in [estimate] + keep:
                    row[f"{cond} | {column}"] = (
                        values.iloc[i - 1 if previous else i][column]
                        if time <= last_time else np.nan
                    )
            rows.append(row)
    return pd.DataFrame(rows)


def completed_bouts(bundle: AnalysisBundle) -> pd.DataFrame:
    frame = bundle.bouts.copy()
    if frame.empty:
        return frame
    frame = frame[frame.onset_known.astype(bool) & frame.exit_known.astype(bool)]
    whole = bundle.windows[bundle.windows.window_kind.eq("whole")][["recording_id", "bin_start_s", "bin_end_s"]]
    frame = frame.merge(whole, on="recording_id", how="inner")
    return frame[frame.start_s.ge(frame.bin_start_s) & frame.start_s.lt(frame.bin_end_s)]


def duration_edges(config: dict) -> list[float]:
    edges = config.get("output", {}).get("bout_duration_bin_edges_seconds", [0, 20, 60, 300, 600, 1200, 1800, None])
    return [np.inf if value is None else float(value) for value in edges]


def bout_histograms(bundle: AnalysisBundle, config: dict) -> pd.DataFrame:
    bouts = completed_bouts(bundle)
    if bouts.empty:
        return pd.DataFrame()
    allowed = set(eligible_metrics(bundle, config).get("recording_id", []))
    bouts = bouts[bouts.recording_id.isin(allowed)]
    if bouts.empty:
        return pd.DataFrame()
    # State duration distributions require completed bouts. They do not
    # masquerade as censoring-aware survival estimates.
    edges = duration_edges(config)
    rows = []
    for mode in ("raw", "genuine_source"):
        subset = bouts if mode == "raw" else bouts[bouts.qualification.eq("yes")]
        for (mouse, condition, session, space, state), part in subset.groupby(
            ["mouse_id", "condition", "session_id", "state_space", "state"], observed=True, dropna=False
        ):
            counts, _ = np.histogram(part.duration_s, bins=edges)
            total = counts.sum()
            for i, count in enumerate(counts):
                label = f"{edges[i]:g}–{edges[i+1]:g}" if np.isfinite(edges[i+1]) else f"≥{edges[i]:g}"
                rows.append({"mouse_id": mouse, "condition": condition, "session_id": session,
                             "state_space": space, "state": state, "mode": mode, "duration_bin": label,
                             "bin_left_s": edges[i], "bin_right_s": edges[i+1], "count": int(count),
                             "percent_bouts": 100 * count / total if total else np.nan,
                             "completed_bouts": int(total)})
    return pd.DataFrame(rows)


def _lag_groups(frame: pd.DataFrame, value: str, bundle: AnalysisBundle):
    """Never average per-epoch probabilities with different epoch lags."""
    if value != "epoch_transition_probability":
        return [("", frame)]
    frame = frame.copy()
    if "epoch_seconds" not in frame:
        epochs = {r.recording_id: r.epoch_seconds for r in bundle.recordings}
        frame["epoch_seconds"] = frame.recording_id.map(epochs)
    lags = frame.epoch_seconds.dropna().unique()
    if len(lags) <= 1:
        return [(f"_{lags[0]:g}s" if len(lags) else "", frame)]
    return [(f"_{lag:g}s", group) for lag, group in frame.groupby("epoch_seconds", observed=True)]


def write_outputs(bundle: AnalysisBundle, survival: dict, statistics: dict, config: dict, output_dir: Path) -> dict[str, Path]:
    output_dir = Path(output_dir)
    data_dir = output_dir / "data"
    prism_dir = output_dir / "prism"
    info_dir = output_dir / "run_info"
    for directory in [data_dir, prism_dir, info_dir]:
        directory.mkdir(parents=True, exist_ok=True)
    artifacts: dict[str, Path] = {}
    frames = {"epochs": bundle.epochs, "bouts": bundle.bouts, "transitions": bundle.transitions,
              "windows": bundle.windows, "metrics": bundle.metrics, "state_summary": bundle.state_summary}
    for group, tables in [("survival", survival), ("statistics", statistics)]:
        for name, frame in tables.items():
            if isinstance(frame, pd.DataFrame):
                frames[f"{group}_{name}"] = frame
    histogram = bout_histograms(bundle, config)
    frames["bout_distributions"] = histogram
    mouse = per_mouse_metrics(bundle, config)
    frames["mouse_summary"] = mouse
    metric_values = [c for c in VALUE_COLUMNS if c in bundle.metrics]
    if not bundle.metrics.empty and metric_values:
        frames["metrics_long"] = bundle.metrics.melt(
            id_vars=[c for c in bundle.metrics if c not in metric_values],
            value_vars=metric_values, var_name="metric", value_name="value"
        )
    else:
        frames["metrics_long"] = pd.DataFrame()
    parquet_status = []
    for name, frame in frames.items():
        path = data_dir / f"{name}.tsv"
        portable = clean_frame(frame)
        if not len(portable.columns):
            portable = pd.DataFrame(columns=["note"])
        portable.to_csv(path, sep="\t", index=False, na_rep="")
        artifacts[name] = path
        if config.get("output", {}).get("write_parquet", False):
            try:
                clean_frame(frame).to_parquet(data_dir / f"{name}.parquet", index=False)
                parquet_status.append({"table": name, "status": "written", "reason": ""})
            except (ImportError, ValueError, TypeError) as exc:
                parquet_status.append({"table": name, "status": "skipped", "reason": str(exc).split("\n")[0]})
    if parquet_status:
        pd.DataFrame(parquet_status).to_csv(info_dir / "parquet_status.tsv", sep="\t", index=False)
    clean_frame(bundle.qc).to_csv(info_dir / "qc.tsv", sep="\t", index=False)
    artifacts["qc"] = info_dir / "qc.tsv"

    summary = {"README": _readme(config, "Complete run summary"), "Input_QC": bundle.qc,
               "Metrics": bundle.metrics, "Mouse_summary": mouse, "State_summary": bundle.state_summary,
               "Survival_summary": survival.get("summaries", pd.DataFrame()),
               "Survival_status": survival.get("status", pd.DataFrame())}
    for name, frame in statistics.items():
        if isinstance(frame, pd.DataFrame):
            summary[f"Statistics_{name}"] = frame
    path = output_dir / "summary.xlsx"
    _write_workbook(path, summary)
    artifacts["summary"] = path

    eligible = eligible_metrics(bundle, config)
    requested = config.get("analysis", {}).get("report_transitions", [])
    if requested and not eligible.empty:
        eligible = eligible[eligible.transition.isin(requested)]
    redundant = _redundant_phase_labels(bundle.windows)
    sessions = bundle.metrics
    if not sessions.empty:
        sessions = sessions[~sessions.window_kind.eq("bin") & ~sessions.bin_label.isin(redundant)]
    sections = eligible
    if not sections.empty:
        sections = sections[~sections.window_kind.eq("bin") & ~sections.bin_label.isin(redundant)]
    for book, values in [
        ("transition_counts", ["transition_count"]),
        ("transition_rates", ["source_time_rate_per_hour", "recording_frequency_per_hour", "epoch_transition_probability", "exit_destination_fraction"]),
    ]:
        tables = {}
        if not sections.empty:
            for (mode, transition, label), group in sections.groupby(
                ["mode", "transition", "bin_label"], observed=True, dropna=False
            ):
                for value in values:
                    shorthand = {"transition_count": "count", "source_time_rate_per_hour": "src_hr", "recording_frequency_per_hour": "rec_hr", "epoch_transition_probability": "epoch_p", "exit_destination_fraction": "exit_p"}[value]
                    for lag, lag_group in _lag_groups(group, value, bundle):
                        tables[f"{shorthand}{lag}_{MODE_NAMES.get(mode, mode)}_{transition}_{label}"] = _pivot_mouse(lag_group, value)
        path = prism_dir / f"{book}.xlsx"
        _write_prism_workbook(path, tables, {"README": _readme(config, book), "Input_QC": bundle.qc,
                                             "Session_values": sessions})
        artifacts[book] = path

    bins = eligible_metrics(bundle, config, bins=True)
    if requested and not bins.empty:
        bins = bins[bins.transition.isin(requested)]
    tables = {}
    supporting = {
        "README": _readme(config, "Time-course XY/grouped tables"),
        "Recording_bins": bundle.metrics[bundle.metrics.window_kind.eq("bin")] if not bundle.metrics.empty else pd.DataFrame(),
    }
    if not bins.empty:
        for (mode, transition), group in bins.groupby(["mode", "transition"], observed=True):
            for value, shorthand in [("transition_count", "count"), ("source_time_rate_per_hour", "src_hr"), ("epoch_transition_probability", "epoch_p")]:
                for lag, lag_group in _lag_groups(group, value, bundle):
                    tables[f"{shorthand}{lag}_{MODE_NAMES.get(mode, mode)}_{transition}"] = _timecourse(lag_group, bundle, config, value)
    path = prism_dir / "timecourses.xlsx"
    _write_prism_workbook(path, tables, supporting)
    artifacts["timecourses"] = path

    tables = {}
    supporting = {
        "README": _readme(config, "Survival, competing risks, and hazard"),
        "Duration_event_long": survival.get("inputs", pd.DataFrame()),
        "KM_long": survival.get("curves", pd.DataFrame()),
        "CIF_long": survival.get("cif", pd.DataFrame()),
        "Hazard_long": survival.get("hazard", pd.DataFrame()),
        "Analysis_status": survival.get("status", pd.DataFrame()),
    }
    for key, estimate in [("curves", "survival"), ("cif", "cumulative_incidence")]:
        frame = survival.get(key, pd.DataFrame())
        if frame.empty:
            continue
        grouping = [c for c in ["state_space", "state", "mode", "cohort", "destination"] if c in frame]
        for fields, part in frame.groupby(grouping, observed=True, dropna=False):
            if not isinstance(fields, tuple):
                fields = (fields,)
            label = f"{'KM' if key == 'curves' else 'CIF'}_" + "_".join(MODE_NAMES.get(str(v), str(v)) for v in fields)
            tables[label] = _curve_xy(part, estimate)
    path = prism_dir / "survival.xlsx"
    _write_prism_workbook(path, tables, supporting)
    artifacts["survival_workbook"] = path

    tables = {}
    supporting = {
        "README": _readme(config, "Completed-bout histograms; onset inside target, full observed duration"),
        "Completed_bouts": completed_bouts(bundle), "Histogram_long": histogram,
    }
    if not histogram.empty:
        for (mode, space, state), group in histogram.groupby(["mode", "state_space", "state"], observed=True):
            grouped = group.groupby(["duration_bin", "bin_left_s", "condition", "mouse_id"], observed=True, dropna=False).percent_bouts.mean().reset_index()
            grouped["replicate"] = grouped.condition.astype(str) + " | " + grouped.mouse_id.astype(str)
            table = grouped.pivot(index=["bin_left_s", "duration_bin"], columns="replicate", values="percent_bouts").reset_index().rename_axis(columns=None)
            tables[f"{MODE_NAMES.get(mode, mode)}_{space}_{state}"] = table
    path = prism_dir / "bout_distributions.xlsx"
    _write_prism_workbook(path, tables, supporting)
    artifacts["bout_distribution_workbook"] = path

    # Index all complete TSV tables and graph-oriented Excel workbooks.
    index = pd.DataFrame([{"artifact": name, "path": str(path.relative_to(output_dir))} for name, path in artifacts.items()])
    index.to_csv(output_dir / "file_index.tsv", sep="\t", index=False)
    artifacts["file_index"] = output_dir / "file_index.tsv"
    return artifacts
