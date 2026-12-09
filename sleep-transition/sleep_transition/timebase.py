"""Explicit target windows and exposure-preserving time bins.

All seconds are relative to ``Recording.start``.  A requested target remains
unchanged when the recording has missing leading/trailing data, so its coverage
has an honest requested-time denominator.  Subwindows partition that target;
they do not truncate or reclassify bouts.
"""
from __future__ import annotations

import math
from datetime import time

import numpy as np
import pandas as pd

from .models import Recording

WINDOW_COLUMNS = [
    "recording_id", "window_id", "window_kind", "bin_index", "bin_label",
    "bin_start_s", "bin_end_s", "zt_start", "zt_end", "expected_seconds",
    "valid_seconds", "coverage", "status",
    "nominal_bin_start_s", "nominal_bin_end_s", "nominal_zt_start",
    "nominal_zt_end", "nominal_bin_seconds", "nominal_bin_coverage",
]


def _clock_seconds(value: str) -> float:
    """Read a wall-clock time without silently accepting an invalid hour."""
    try:
        parsed = time.fromisoformat(str(value))
    except (TypeError, ValueError) as exc:
        raise ValueError(f"Invalid clock time {value!r}; use HH:MM[:SS]") from exc
    if parsed.tzinfo is not None:
        raise ValueError("Clock settings must be local times without a UTC offset")
    return (parsed.hour * 3600 + parsed.minute * 60 + parsed.second
            + parsed.microsecond / 1e6)


def _local_datetime(midnight: pd.Timestamp, seconds: float) -> pd.Timestamp:
    # Localize the actual local date/time, rather than assuming that a local day
    # always consists of 86400 elapsed seconds in a daylight-saving timezone.
    naive = midnight.tz_localize(None) + pd.Timedelta(seconds=seconds)
    return naive.tz_localize(midnight.tz, ambiguous="raise", nonexistent="raise")


def _target_bounds(recording: Recording, config: dict,
                   midnight: pd.Timestamp, zt_anchor: pd.Timestamp) -> tuple[float, float]:
    specification = config["analysis"]["window"]
    basis = specification["basis"]
    lower, upper = specification.get("start"), specification.get("end")
    if basis == "recording":
        start = 0.0 if lower is None else float(lower)
        end = float(recording.end_seconds) if upper is None else float(upper)
    elif basis == "zt":
        if lower is None or upper is None:
            raise ValueError("ZT windows require explicit start and end hours")
        lower, upper = float(lower), float(upper)
        if upper <= lower:
            upper += 24.0
        start = (zt_anchor + pd.Timedelta(hours=lower) - recording.start).total_seconds()
        end = (zt_anchor + pd.Timedelta(hours=upper) - recording.start).total_seconds()
    elif basis == "clock":
        if lower is None or upper is None:
            raise ValueError("Clock windows require explicit start and end times")
        lower_s, upper_s = _clock_seconds(lower), _clock_seconds(upper)
        if upper_s <= lower_s:
            upper_s += 86400.0
        start = (_local_datetime(midnight, lower_s) - recording.start).total_seconds()
        end = (_local_datetime(midnight, upper_s) - recording.start).total_seconds()
    else:
        raise ValueError(f"Unknown window basis {basis!r}")
    if not math.isfinite(start) or not math.isfinite(end) or end <= start:
        raise ValueError("Analysis window must have finite start < end")
    return float(start), float(end)


def build_windows(recording: Recording, config: dict) -> pd.DataFrame:
    """Return whole, bin and optional light/dark windows with exact coverage.

    ``status`` here describes coverage only (complete/partial/no_data).  Overall
    recording eligibility and accepted edge loss are assessed by the metrics
    layer.  Adjacent windows are left-closed, right-open, including when a
    transition occurs exactly at the bin boundary.
    """
    if recording.start.tzinfo is None:
        raise ValueError("Recording.start must be timezone-aware")
    timezone = config["time"]["timezone"]
    local_start = recording.start.tz_convert(timezone)
    midnight = local_start.normalize()
    lights_on_s = _clock_seconds(config["time"]["lights_on"])
    lights_off_s = _clock_seconds(config["time"]["lights_off"])
    if math.isclose(lights_on_s, lights_off_s, abs_tol=1e-9):
        raise ValueError("lights_on and lights_off must differ")
    zt_anchor = _local_datetime(midnight, lights_on_s)
    anchor_s = (zt_anchor - recording.start).total_seconds()
    start, end = _target_bounds(recording, config, midnight, zt_anchor)

    epochs = recording.epochs
    if epochs.empty:
        intervals = np.empty((0, 2), dtype=float)
    else:
        valid = (epochs["state"].isin(["W", "NR", "R"]) &
                 (epochs["end_s"] > epochs["start_s"]))
        intervals = epochs.loc[valid, ["start_s", "end_s"]].to_numpy(dtype=float)
    rows: list[dict] = []

    def add(kind: str, window_id: str, label: str, left: float,
            right: float, index: int | None, nominal_left: float | None = None,
            nominal_right: float | None = None) -> None:
        expected = float(right - left)
        if expected <= 1e-9:
            return
        if len(intervals):
            valid_s = float(np.maximum(0.0, np.minimum(intervals[:, 1], right)
                                      - np.maximum(intervals[:, 0], left)).sum())
        else:
            valid_s = 0.0
        # Input intervals must not overlap; tolerate floating-point summation.
        if valid_s > expected + 1e-6:
            raise ValueError(f"{recording.path.name}: overlapping epoch intervals")
        valid_s = min(expected, valid_s)
        coverage = valid_s / expected
        nominal_left = float(left if nominal_left is None else nominal_left)
        nominal_right = float(right if nominal_right is None else nominal_right)
        nominal_seconds = nominal_right - nominal_left
        status = ("complete" if math.isclose(valid_s, expected, abs_tol=1e-6)
                  else "no_data" if valid_s <= 1e-9 else "partial")
        rows.append(dict(
            recording_id=recording.recording_id, window_id=window_id,
            window_kind=kind, bin_index=index, bin_label=label,
            bin_start_s=float(left), bin_end_s=float(right),
            zt_start=(left - anchor_s) / 3600.0,
            zt_end=(right - anchor_s) / 3600.0,
            expected_seconds=expected, valid_seconds=valid_s,
            coverage=coverage, status=status,
            nominal_bin_start_s=nominal_left, nominal_bin_end_s=nominal_right,
            nominal_zt_start=(nominal_left - anchor_s) / 3600.0,
            nominal_zt_end=(nominal_right - anchor_s) / 3600.0,
            nominal_bin_seconds=nominal_seconds,
            nominal_bin_coverage=valid_s / nominal_seconds,
        ))

    add("whole", "whole", "whole", start, end, None)
    bin_width = float(config["analysis"]["bin_seconds"])
    if not math.isfinite(bin_width) or bin_width <= 0:
        raise ValueError("bin_seconds must be positive and finite")
    bin_basis = config["analysis"]["bin_basis"]
    if bin_basis == "zt":
        origin = float(anchor_s)
    elif bin_basis == "recording":
        origin = 0.0
    else:
        raise ValueError(f"Unknown bin_basis {bin_basis!r}")
    first = math.floor((start - origin) / bin_width)
    last = math.ceil((end - origin) / bin_width)
    if last - first > 1_000_000:
        raise ValueError("Requested window creates more than one million bins")
    for number in range(first, last):
        grid_left = origin + number * bin_width
        grid_right = grid_left + bin_width
        left, right = max(start, grid_left), min(end, grid_right)
        zt_left, zt_right = (grid_left - anchor_s) / 3600, (grid_right - anchor_s) / 3600
        if bin_basis == "zt":
            day = math.floor(zt_left / 24)
            within = zt_left - 24 * day
            right_within = zt_right - 24 * day
            label = f"D{day} ZT{within:g}-{right_within:g}"
        else:
            label = f"recording {grid_left:g}-{grid_right:g}s"
        # Stable grid number and nominal label prevent a preceding two-second
        # fragment from shifting every later bin relative to another mouse.
        add("bin", f"bin_{number:04d}", label, left, right, number, grid_left, grid_right)

    if config["analysis"].get("include_light_dark", True):
        # Enumerate local calendar days spanning the target, preserving distinct
        # phase windows across days.  Phase windows are clipped to TARGET only.
        absolute_left = recording.start + pd.Timedelta(seconds=start)
        absolute_right = recording.start + pd.Timedelta(seconds=end)
        first_date = absolute_left.tz_convert(timezone).normalize().tz_localize(None)
        last_date = absolute_right.tz_convert(timezone).normalize().tz_localize(None)
        days = (last_date - first_date).days + 3
        start_day = first_date - pd.Timedelta(days=1)
        light_length = (lights_off_s - lights_on_s) % 86400.0
        for step in range(days):
            naive_midnight = start_day + pd.Timedelta(days=step)
            day_midnight = naive_midnight.tz_localize(timezone)
            light_start = _local_datetime(day_midnight, lights_on_s)
            light_end = _local_datetime(day_midnight, lights_on_s + light_length)
            dark_end = _local_datetime(day_midnight, lights_on_s + 86400.0)
            cycle = (naive_midnight - midnight.tz_localize(None)).days
            for kind, phase_start, phase_end in (
                    ("light", light_start, light_end), ("dark", light_end, dark_end)):
                left = max(start, (phase_start - recording.start).total_seconds())
                right = min(end, (phase_end - recording.start).total_seconds())
                if right > left + 1e-9:
                    add(kind, f"{kind}_{cycle:04d}", f"D{cycle} {kind}", left, right, cycle)
    return pd.DataFrame(rows, columns=WINDOW_COLUMNS)
