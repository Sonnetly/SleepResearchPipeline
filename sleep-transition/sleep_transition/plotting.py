"""Prism-like, individual-mouse figures with explicitly recorded fonts."""
from __future__ import annotations

import json
import os
from pathlib import Path
import tempfile
import warnings

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "sleep-transition-matplotlib"))
import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .models import AnalysisBundle
from .export import eligible_metrics, per_mouse_metrics, bout_histograms, bin_coordinates, ELIGIBLE_QC

MODE_LABELS = {"raw": "Raw", "genuine_source": "Genuine source", "genuine_both": "Genuine both"}
STATE_PANELS = [("stage", "W"), ("binary", "S"), ("stage", "NR"), ("stage", "R")]
COLORS = ["#777777", "#2479B8", "#D55E00", "#009E73", "#CC79A7", "#E6AB02", "#56B4E9", "#000000"]


def _font_and_style(config: dict, output_dir: Path) -> dict:
    options = config.get("output", {})
    requested = options.get("font_family", "Arial")
    explicit = options.get("font_path")
    if explicit:
        path = Path(explicit)
        if not path.is_file():
            raise ValueError(f"Configured font_path does not exist: {path}")
        font_manager.fontManager.addfont(str(path))
        actual = font_manager.FontProperties(fname=str(path)).get_name()
        font_path = str(path)
    else:
        try:
            font_path = font_manager.findfont(font_manager.FontProperties(family=requested), fallback_to_default=False)
            actual = font_manager.FontProperties(fname=font_path).get_name()
        except ValueError:
            actual = "DejaVu Sans"
            for fallback in ("Liberation Sans", "DejaVu Sans"):
                try:
                    font_path = font_manager.findfont(font_manager.FontProperties(family=fallback), fallback_to_default=False)
                    actual = font_manager.FontProperties(fname=font_path).get_name()
                    break
                except ValueError:
                    continue
            warnings.warn(f"Font {requested!r} is unavailable; figures use {actual!r}. Set output.font_path to an installed font file.", RuntimeWarning, stacklevel=2)
    info = {"requested_font": requested, "actual_font": actual, "font_path": font_path,
            "fallback_used": actual.casefold() != requested.casefold(),
            "note": "Fonts are detected, not silently claimed. SVG uses text paths for portable appearance."}
    (output_dir / "run_info").mkdir(parents=True, exist_ok=True)
    (output_dir / "run_info" / "font_info.json").write_text(json.dumps(info, indent=2, ensure_ascii=False) + "\n")
    plt.rcParams.update({
        "font.family": actual, "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 10,
        "axes.linewidth": 1.0, "axes.spines.top": False, "axes.spines.right": False,
        "xtick.direction": "out", "ytick.direction": "out", "xtick.major.width": .9,
        "ytick.major.width": .9, "legend.frameon": False, "legend.fontsize": 8,
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "path",
        "savefig.facecolor": "white", "figure.facecolor": "white", "axes.grid": False,
    })
    return info


def _conditions(bundle: AnalysisBundle, config: dict) -> list[str]:
    conditions = sorted({str(r.condition) for r in bundle.recordings})
    reference = str(config.get("comparison", {}).get("reference_condition", "sham"))
    return sorted(conditions, key=lambda v: (v != reference, v))


def _axes_grid(n: int, title: str, *, cols: int = 4) -> tuple[plt.Figure, list]:
    columns = min(cols, max(1, n))
    rows = max(1, int(np.ceil(n / columns)))
    fig, axes = plt.subplots(rows, columns, figsize=(3.0 * columns, 2.9 * rows), squeeze=False)
    flat = list(axes.flat)
    for ax in flat[n:]:
        ax.set_visible(False)
    fig.suptitle(title, fontsize=12, y=1.01)
    return fig, flat[:n]


def _no_values(ax, title: str = "No eligible observations") -> None:
    ax.text(.5, .5, title, transform=ax.transAxes, ha="center", va="center", fontsize=8, color="#666666", wrap=True)


def _save(fig: plt.Figure, relative_stem: str, title: str, category: str,
          config: dict, output_dir: Path, results: list[dict]) -> None:
    fig.tight_layout()
    formats = config.get("output", {}).get("formats", ["png", "pdf", "svg"])
    files = []
    for suffix in formats:
        path = output_dir / f"{relative_stem}.{suffix}"
        path.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(path, dpi=config.get("output", {}).get("dpi", 300), bbox_inches="tight")
        files.append(path.relative_to(output_dir).as_posix())
    plt.close(fig)
    if files:
        preferred = next((p for p in files if p.endswith(".png")), next((p for p in files if p.endswith(".svg")), files[0]))
        results.append({"path": preferred, "title": title, "category": category, "formats": files})


def _sem(values: pd.Series, mode: str = "sem") -> float:
    values = pd.to_numeric(values, errors="coerce").dropna()
    if len(values) < 2 or mode == "none":
        return 0.0
    return float(values.std(ddof=1) if mode == "sd" else values.sem())


def _points(ax, frame: pd.DataFrame, value: str, conditions: list[str], colors: dict,
            error: str, *, paired: bool = True) -> None:
    if frame.empty or value not in frame or frame[value].notna().sum() == 0:
        _no_values(ax)
        ax.set_xticks(range(len(conditions)), conditions, rotation=30, ha="right")
        return
    values = frame.groupby(["mouse_id", "condition"], observed=True)[value].mean().unstack("condition")
    mice = sorted(values.index.astype(str))
    jitters = {mouse: ((i + .5) / max(1, len(mice)) - .5) * .22 for i, mouse in enumerate(mice)}
    if paired:
        for mouse, row in values.iterrows():
            x, y = [], []
            for i, condition in enumerate(conditions):
                number = row.get(condition, np.nan)
                if pd.notna(number) and np.isfinite(number):
                    x.append(i + jitters[str(mouse)])
                    y.append(number)
            if len(x) >= 2:
                ax.plot(x, y, color="#B9B9B9", linewidth=.65, zorder=1)
    for i, condition in enumerate(conditions):
        part = values[condition].dropna() if condition in values else pd.Series(dtype=float)
        if part.empty:
            continue
        x = [i + jitters[str(mouse)] for mouse in part.index]
        ax.scatter(x, part.values, color=colors[condition], s=23, edgecolors="white", linewidths=.4, zorder=3)
        ax.errorbar(i, part.mean(), yerr=_sem(part, error), color="#202020", marker="_", markersize=15,
                    capsize=4, elinewidth=1.1, linewidth=1.1, zorder=4)
    labels = [f"{condition}\n(n={int(values[condition].notna().sum()) if condition in values else 0})"
              for condition in conditions]
    ax.set_xticks(range(len(conditions)), labels, rotation=30, ha="right")
    ax.set_xlim(-.5, len(conditions) - .5)
    ax.set_ylim(bottom=0)


def _shade_zt(ax, config: dict, lower: float, upper: float) -> None:
    if config.get("analysis", {}).get("bin_basis", "zt") != "zt" or upper <= lower:
        return
    def hours(clock: str) -> float:
        parts = [float(x) for x in clock.split(":")]
        return parts[0] + parts[1] / 60 + (parts[2] / 3600 if len(parts) > 2 else 0)
    on = hours(config.get("time", {}).get("lights_on", "07:00"))
    off = hours(config.get("time", {}).get("lights_off", "19:00"))
    light_duration = (off - on) % 24
    for day in range(int(np.floor(lower / 24)) - 1, int(np.ceil(upper / 24)) + 1):
        a, b = max(lower, day * 24 + light_duration), min(upper, (day + 1) * 24)
        if b > a:
            ax.axvspan(a, b, color="#EEEEEE", zorder=0)


def _scalar_plots(bundle: AnalysisBundle, config: dict, output_dir: Path,
                  results: list[dict], conditions: list[str], colors: dict) -> None:
    mouse = per_mouse_metrics(bundle, config)
    directions = config.get("analysis", {}).get("report_transitions", [])
    error = config.get("output", {}).get("group_error", "sem")
    for mode in ("raw", "genuine_source", "genuine_both"):
        for value, basename, label in [
            ("transition_count", "transition_counts", "Transitions / target window"),
            ("source_time_rate_per_hour", "transition_rates", "Transitions / source-state hour"),
        ]:
            title = f"{MODE_LABELS[mode]}: {label.lower()}"
            fig, axes = _axes_grid(len(directions), title)
            subset = mouse[mouse["mode"].eq(mode) & mouse.window_kind.eq("whole")] if not mouse.empty else mouse
            for ax, direction in zip(axes, directions):
                part = subset[subset.transition.eq(direction)] if not subset.empty else subset
                _points(ax, part, value, conditions, colors, error, paired=config.get("comparison", {}).get("paired", True))
                ax.set_title(direction.replace("_to_", " → "))
                ax.set_ylabel(label)
            _save(fig, f"figures/{mode}/{basename}", title + f"; mouse means ± {error.upper()}", MODE_LABELS[mode], config, output_dir, results)


def _timecourse_plots(bundle: AnalysisBundle, config: dict, output_dir: Path,
                      results: list[dict], conditions: list[str], colors: dict) -> None:
    frame = eligible_metrics(bundle, config, bins=True)
    directions = config.get("analysis", {}).get("report_transitions", [])
    if frame.empty:
        return
    frame = bin_coordinates(frame, bundle, config)
    frame["x"] = frame.time_hours
    if config.get("analysis", {}).get("bin_basis", "zt") == "zt":
        xlabel = "Zeitgeber time (h)"
    else:
        xlabel = "Time from recording start (h)"
    for mode in ("raw", "genuine_source", "genuine_both"):
        for value, basename, label in [
            ("transition_count", "count_timecourse", "Transitions / bin"),
            ("source_time_rate_per_hour", "rate_timecourse", "Transitions / source-state hour"),
        ]:
            title = f"{MODE_LABELS[mode]}: {label.lower()} over time"
            fig, axes = _axes_grid(len(directions), title)
            subset = frame[frame["mode"].eq(mode)]
            for ax, direction in zip(axes, directions):
                part = subset[subset.transition.eq(direction)]
                observed = False
                for condition in conditions:
                    cpart = part[part.condition.eq(condition)]
                    if cpart.empty:
                        continue
                    mice = cpart.groupby(["mouse_id", "bin_index"], observed=True, dropna=False).agg(
                        value=(value, "mean"), x=("x", "mean")
                    ).reset_index()
                    for _, animal in mice.groupby("mouse_id", observed=True):
                        animal = animal.sort_values("bin_index")
                        ax.plot(animal.x, animal.value, color=colors[condition], linewidth=.6, alpha=.23)
                    grouped = mice.groupby("bin_index", observed=True).agg(x=("x", "mean"), mean=("value", "mean"))
                    errors = mice.groupby("bin_index", observed=True).value.apply(lambda v: _sem(v, config.get("output", {}).get("group_error", "sem")))
                    if grouped["mean"].notna().any():
                        ax.errorbar(grouped.x, grouped["mean"], yerr=errors, color=colors[condition], marker="o", markersize=3,
                                    linewidth=1.5, capsize=2, label=f"{condition} (n={mice.mouse_id.nunique()})")
                        observed = True
                ax.set_title(direction.replace("_to_", " → "))
                ax.set_xlabel(xlabel)
                ax.set_ylabel(label)
                ax.set_ylim(bottom=0)
                if observed:
                    lower = float(part.x.min() - config.get("analysis", {}).get("bin_seconds", 3600) / 7200)
                    upper = float(part.x.max() + config.get("analysis", {}).get("bin_seconds", 3600) / 7200)
                    _shade_zt(ax, config, lower, upper)
                    ax.legend()
                else:
                    _no_values(ax)
            _save(fig, f"figures/{mode}/{basename}", title, MODE_LABELS[mode], config, output_dir, results)


def _survival_plots(survival: dict, config: dict, output_dir: Path, results: list[dict],
                    conditions: list[str], colors: dict) -> None:
    curves = survival.get("curves", pd.DataFrame())
    hazard = survival.get("hazard", pd.DataFrame())
    cif = survival.get("cif", pd.DataFrame())
    for mode in ("raw", "genuine_source"):
        if not curves.empty:
            title = f"{MODE_LABELS[mode]}: state retention survival (pooled bouts, descriptive)"
            fig, axes = _axes_grid(4, title, cols=2)
            for ax, (space, state) in zip(axes, STATE_PANELS):
                subset = curves[(curves.state_space.eq(space)) & curves.state.eq(state) & curves["mode"].eq(mode) & curves.cohort.eq("whole")]
                for condition in conditions:
                    part = subset[subset.condition.eq(condition)].sort_values("time_s")
                    if part.empty:
                        continue
                    n = int(part.n_mice.max())
                    ax.step(part.time_s / 60, part.survival * 100, where="post", color=colors[condition], linewidth=1.6, label=f"{condition} (n={n} mice)")
                    if {"ci_lower", "ci_upper"} <= set(part) and part.ci_lower.notna().any():
                        ax.fill_between(part.time_s / 60, part.ci_lower * 100, part.ci_upper * 100, step="post", color=colors[condition], alpha=.15)
                ax.set_title(state)
                ax.set_xlabel("Bout duration (min)")
                ax.set_ylabel("Remaining in state (%)")
                ax.set_ylim(0, 103)
                if subset.empty:
                    _no_values(ax)
                else:
                    ax.legend()
            _save(fig, f"figures/{mode}/survival", title, "Survival and hazard", config, output_dir, results)
        if not hazard.empty:
            title = f"{MODE_LABELS[mode]}: duration-dependent exit hazard"
            fig, axes = _axes_grid(4, title, cols=2)
            for ax, (space, state) in zip(axes, STATE_PANELS):
                subset = hazard[hazard.state_space.eq(space) & hazard.state.eq(state) & hazard["mode"].eq(mode) & hazard.cohort.eq("whole")]
                for condition in conditions:
                    part = subset[subset.condition.eq(condition)].sort_values("age_start_s")
                    if not part.empty:
                        x = (part.age_start_s + part.age_end_s) / 120
                        ax.plot(x, part.hazard_per_minute, marker="o", markersize=3, linewidth=1.4, color=colors[condition], label=condition)
                ax.set_title(state)
                ax.set_xlabel("Bout age (min)")
                ax.set_ylabel("Exits / bout-age exposure min")
                ax.set_ylim(bottom=0)
                if subset.empty:
                    _no_values(ax)
                else:
                    ax.legend()
            _save(fig, f"figures/{mode}/hazard", title, "Survival and hazard", config, output_dir, results)
        if not cif.empty:
            directions = config.get("analysis", {}).get("report_transitions", [])
            title = f"{MODE_LABELS[mode]}: destination-specific cumulative incidence"
            fig, axes = _axes_grid(len(directions), title)
            for ax, direction in zip(axes, directions):
                source, target = direction.split("_to_")
                space = "binary" if "S" in (source, target) else "stage"
                subset = cif[cif.state_space.eq(space) & cif.state.eq(source) & cif.destination.eq(target) & cif["mode"].eq(mode) & cif.cohort.eq("whole")]
                for condition in conditions:
                    part = subset[subset.condition.eq(condition)].sort_values("time_s")
                    if part.empty:
                        continue
                    ax.step(part.time_s / 60, part.cumulative_incidence * 100, where="post", linewidth=1.5, color=colors[condition], label=condition)
                    if {"ci_lower", "ci_upper"} <= set(part) and part.ci_lower.notna().any():
                        ax.fill_between(part.time_s / 60, part.ci_lower * 100, part.ci_upper * 100, step="post", color=colors[condition], alpha=.15)
                ax.set_title(direction.replace("_to_", " → "))
                ax.set_xlabel("Bout duration (min)")
                ax.set_ylabel("Cumulative incidence (%)")
                ax.set_ylim(0, 103)
                if subset.empty:
                    _no_values(ax)
                else:
                    ax.legend()
            _save(fig, f"figures/{mode}/cumulative_incidence", title, "Survival and hazard", config, output_dir, results)


def _duration_plots(bundle: AnalysisBundle, config: dict, output_dir: Path, results: list[dict],
                    conditions: list[str], colors: dict) -> None:
    histogram = bout_histograms(bundle, config)
    if histogram.empty:
        return
    if "qc_status" in histogram:
        histogram = histogram[histogram.qc_status.isin(ELIGIBLE_QC)]
    for mode in ("raw", "genuine_source"):
        title = f"{MODE_LABELS[mode]}: completed-bout duration distribution"
        fig, axes = _axes_grid(4, title, cols=2)
        for ax, (space, state) in zip(axes, STATE_PANELS):
            subset = histogram[histogram.state_space.eq(space) & histogram.state.eq(state) & histogram["mode"].eq(mode)]
            if subset.empty:
                _no_values(ax)
                ax.set_title(state)
                continue
            mice = subset.groupby(["mouse_id", "condition", "bin_left_s", "duration_bin"], observed=True, dropna=False).percent_bouts.mean().reset_index()
            labels = mice[["bin_left_s", "duration_bin"]].drop_duplicates().sort_values("bin_left_s")
            x = np.arange(len(labels))
            width = .75 / max(1, len(conditions))
            for i, condition in enumerate(conditions):
                part = mice[mice.condition.eq(condition)]
                grouped = part.groupby("bin_left_s", observed=True).percent_bouts
                means = grouped.mean().reindex(labels.bin_left_s).to_numpy()
                errors = grouped.apply(lambda v: _sem(v, config.get("output", {}).get("group_error", "sem"))).reindex(labels.bin_left_s).fillna(0).to_numpy()
                ax.bar(x + (i - (len(conditions) - 1) / 2) * width, means, width=width, yerr=errors,
                       color=colors[condition], alpha=.8, capsize=2, label=condition)
            ax.set_title(state)
            ax.set_xticks(x, labels.duration_bin, rotation=35, ha="right")
            ax.set_xlabel("Bout duration (s); intervals [left, right)")
            ax.set_ylabel("Completed bouts (%)")
            ax.set_ylim(bottom=0)
            ax.legend()
        _save(fig, f"figures/{mode}/bout_duration_distribution", title + "; censored bouts excluded", "Bout durations", config, output_dir, results)


def _occupancy_plot(bundle: AnalysisBundle, config: dict, output_dir: Path, results: list[dict], conditions: list[str], colors: dict) -> None:
    frame = bundle.state_summary
    if frame.empty:
        return
    frame = frame[frame.state_space.eq("stage") & frame["mode"].eq("raw") & frame.window_kind.eq("whole")]
    allowed = set(eligible_metrics(bundle, config).get("recording_id", []))
    frame = frame[frame.recording_id.isin(allowed)]
    if frame.empty:
        return
    mice = frame.groupby(["mouse_id", "condition", "state"], observed=True).state_fraction.mean().reset_index()
    mice["percent"] = mice.state_fraction * 100
    fig, axes = _axes_grid(3, "State occupancy; equal weight per mouse", cols=3)
    for ax, state in zip(axes, ["W", "NR", "R"]):
        _points(ax, mice[mice.state.eq(state)], "percent", conditions, colors, config.get("output", {}).get("group_error", "sem"), paired=config.get("comparison", {}).get("paired", True))
        ax.set_title(state)
        ax.set_ylabel("Valid recording time (%)")
        ax.set_ylim(0, 103)
    _save(fig, "figures/state_occupancy", "State occupancy", "Input and state time", config, output_dir, results)


def _coverage_plot(bundle: AnalysisBundle, config: dict, output_dir: Path, results: list[dict]) -> None:
    bins = bundle.windows[bundle.windows.window_kind.eq("bin")].copy() if not bundle.windows.empty else pd.DataFrame()
    if bins.empty:
        return
    info = {r.recording_id: f"{r.mouse_id} | {r.condition} | {r.session_id}" for r in bundle.recordings}
    bins["recording"] = bins.recording_id.map(info)
    matrix = bins.pivot_table(index="recording", columns="bin_index", values="coverage", aggfunc="mean", dropna=False)
    fig, ax = plt.subplots(figsize=(max(5, min(14, matrix.shape[1] * .65 + 3)), max(2.8, min(18, matrix.shape[0] * .35 + 1.5))))
    values = np.ma.masked_invalid(matrix.to_numpy())
    cmap = plt.get_cmap("Blues").copy()
    cmap.set_bad("#DDDDDD")
    im = ax.imshow(values, vmin=0, vmax=1, cmap=cmap, aspect="auto")
    labels = bins.groupby("bin_index", observed=True).bin_label.first()
    ax.set_xticks(range(matrix.shape[1]), [labels.get(i, str(i)) for i in matrix.columns], rotation=35, ha="right")
    ax.set_yticks(range(matrix.shape[0]), matrix.index)
    ax.set_title("Valid coverage per target time bin")
    fig.colorbar(im, ax=ax, label="Valid / expected seconds")
    _save(fig, "figures/coverage", "Input coverage", "Input and state time", config, output_dir, results)


def _hr_plot(statistics: dict, config: dict, output_dir: Path, results: list[dict]) -> None:
    frame = statistics.get("cox", pd.DataFrame())
    if frame.empty:
        return
    def column(candidates):
        return next((c for c in candidates if c in frame), None)
    hr = column(["hazard_ratio", "hr", "exp_coef"])
    low = column(["ci_lower", "hr_ci_lower", "hazard_ratio_lower"])
    high = column(["ci_upper", "hr_ci_upper", "hazard_ratio_upper"])
    if not (hr and low and high):
        return
    part = frame.dropna(subset=[hr, low, high])
    part = part[part[low].gt(0) & part[hr].gt(0) & part[high].ge(part[low])]
    part = part[np.isfinite(part[[hr, low, high]]).all(axis=1)]
    if part.empty:
        return
    for index, begin in enumerate(range(0, len(part), 40)):
        page = part.iloc[begin:begin + 40]
        fig, ax = plt.subplots(figsize=(10, max(3, .3 * len(page) + 1.5)))
        y = np.arange(len(page))
        # Percentile bootstrap CIs need not contain the original point estimate.
        # Draw endpoints directly instead of passing potentially negative xerr.
        ax.hlines(y, page[low], page[high], color="#2479B8", linewidth=1.3)
        ax.plot(page[hr], y, "o", color="#2479B8", markersize=4)
        def label(row):
            direction = f"{row.get('state', '')} → {row.get('destination', '')}"
            contrast = f"{row.get('condition', '')}/{row.get('reference_condition', '')}"
            return " | ".join([str(row.get("mode", "")), direction,
                               str(row.get("cohort", "")), contrast])
        ax.set_yticks(y, page.apply(label, axis=1))
        ax.axvline(1, color="#777777", linestyle="--", linewidth=1)
        ax.set_xscale("log")
        ax.set_xlabel("Cause-specific hazard ratio (95% mouse-bootstrap CI)")
        ax.set_title("Condition comparison · exploratory")
        stem = "figures/hazard_ratios" + (f"_{index + 1:02d}" if len(part) > 40 else "")
        _save(fig, stem, "Cause-specific hazard ratios", "Condition comparisons", config, output_dir, results)


def create_figures(bundle: AnalysisBundle, survival: dict, statistics: dict,
                   config: dict, output_dir: Path) -> list[dict]:
    """Create figure panels and return report-ready relative file references."""
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    _font_and_style(config, output_dir)
    conditions = _conditions(bundle, config)
    colors = {condition: COLORS[i % len(COLORS)] for i, condition in enumerate(conditions)}
    results: list[dict] = []
    if not config.get("output", {}).get("figures", True):
        return results
    _scalar_plots(bundle, config, output_dir, results, conditions, colors)
    _timecourse_plots(bundle, config, output_dir, results, conditions, colors)
    _survival_plots(survival, config, output_dir, results, conditions, colors)
    _duration_plots(bundle, config, output_dir, results, conditions, colors)
    _occupancy_plot(bundle, config, output_dir, results, conditions, colors)
    _coverage_plot(bundle, config, output_dir, results)
    _hr_plot(statistics, config, output_dir, results)
    info_path = output_dir / "run_info" / "figures.json"
    info_path.write_text(json.dumps(results, ensure_ascii=False, indent=2) + "\n")
    return results
