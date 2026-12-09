"""Read timestamped score exports without deleting missing observations."""
from __future__ import annotations

import csv
import hashlib
import math
import re
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

from .models import Recording


def _local_timestamp(value: str, timezone: str) -> pd.Timestamp:
    stamp = pd.Timestamp(value)
    return stamp.tz_localize(timezone, ambiguous="raise", nonexistent="raise") if stamp.tzinfo is None else stamp.tz_convert(timezone)


def _decode_text(path: Path) -> tuple[str, bytes]:
    raw = path.read_bytes()
    for encoding in ("utf-8-sig", "cp949", "cp1252"):
        try:
            return raw.decode(encoding), raw
        except UnicodeDecodeError:
            continue
    raise ValueError(f"Cannot decode score file: {path}")


def _excluded(value: object) -> bool:
    return str(value or "").strip().casefold() in {"1", "true", "yes", "y"}


def _discover(config: dict, input_directory: Path | None) -> list[dict]:
    opts = config["input"]
    directory = Path(input_directory or opts["directory"]).resolve()
    manifest = opts.get("manifest")
    aliases = {str(k): str(v) for k, v in opts.get("mouse_id_aliases", {}).items()}
    if manifest:
        manifest_path = Path(manifest).resolve()
        text, _ = _decode_text(manifest_path)
        delimiter = "\t" if manifest_path.suffix.lower() in {".tsv", ".txt"} else ","
        reader = csv.DictReader(text.splitlines(), delimiter=delimiter)
        if not {"path", "mouse_id", "condition"}.issubset(reader.fieldnames or []):
            raise ValueError("Manifest requires path, mouse_id, condition columns")
        items = []
        for row in reader:
            if _excluded(row.get("exclude")):
                continue
            path = Path(row["path"]).expanduser()
            if not path.is_absolute():
                path = manifest_path.parent / path
            items.append(dict(path=path.resolve(), mouse_id=row["mouse_id"].strip(),
                              condition=row["condition"].strip(), session_id=(row.get("session_id") or "").strip()))
    else:
        if not directory.is_dir():
            raise ValueError(f"Input directory does not exist: {directory}")
        pattern = re.compile(opts["filename_pattern"])
        output_dir = Path(config["output"]["directory"]).resolve()
        exclude_output = output_dir != directory and output_dir.is_relative_to(directory)
        paths = directory.rglob(opts["glob"]) if opts["recursive"] else directory.glob(opts["glob"])
        items = []
        for path in sorted(paths):
            if not path.is_file() or (exclude_output and path.resolve().is_relative_to(output_dir)):
                continue
            match = pattern.fullmatch(path.name)
            if not match:
                raise ValueError(f"Score filename does not match filename_pattern: {path.name}")
            groups = match.groupdict()
            items.append(dict(path=path.resolve(), mouse_id=groups["mouse_id"], condition=groups["condition"],
                              session_id=groups.get("session_id", "") or ""))
    if not items:
        raise ValueError("No score files selected")
    seen_paths = set()
    for item in items:
        if not item["mouse_id"] or not item["condition"]:
            raise ValueError(f"Missing mouse_id/condition: {item['path']}")
        if not item["path"].is_file():
            raise ValueError(f"Score file not found: {item['path']}")
        if item["path"] in seen_paths:
            raise ValueError(f"Same file selected more than once: {item['path']}")
        seen_paths.add(item["path"])
        item["raw_mouse_id"] = item["mouse_id"]
        item["mouse_id"] = aliases.get(item["mouse_id"], item["mouse_id"])
        case = opts["condition_case"]
        if case == "lower":
            item["condition"] = item["condition"].lower()
        elif case == "upper":
            item["condition"] = item["condition"].upper()
    counts = Counter((x["mouse_id"], x["condition"]) for x in items)
    seen_keys = set()
    for item in items:
        pair = (item["mouse_id"], item["condition"])
        if counts[pair] > 1 and not item["session_id"]:
            raise ValueError(f"Multiple recordings for {pair}; provide distinct session_id values in a manifest")
        key = (*pair, item["session_id"])
        if key in seen_keys:
            raise ValueError(f"Duplicate mouse/condition/session: {key}")
        seen_keys.add(key)
    return items


def _load_one(item: dict, config: dict) -> Recording:
    path = item["path"]
    opts, time = config["input"], config["time"]
    text, raw = _decode_text(path)
    rows = list(csv.reader(text.splitlines(), delimiter="\t"))
    header = {}
    table_index = None
    for i, row in enumerate(rows):
        if not row:
            continue
        first = row[0].strip()
        if first.casefold() == "date":
            table_index = i
            break
        key = first.rstrip(":").casefold()
        if key in {"start", "end", "count", "channels"}:
            header[key] = [cell.strip() for cell in row[1:] if cell.strip()]
    if table_index is None:
        raise ValueError(f"{path.name}: no Date/Time score table found")
    names = [cell.strip() for cell in rows[table_index]]
    lookup = {name.casefold(): i for i, name in enumerate(names)}
    required = {"date", "time", "time from start"}
    if not required.issubset(lookup):
        raise ValueError(f"{path.name}: requires Date, Time, Time from Start")
    explicit = opts.get("score_column")
    score_columns = [name for name in names if name.casefold().endswith("_numeric")]
    if explicit:
        if explicit.casefold() not in lookup:
            raise ValueError(f"{path.name}: score_column {explicit!r} not found")
        score_column = lookup[explicit.casefold()]
    elif len(score_columns) == 1:
        score_column = lookup[score_columns[0].casefold()]
    else:
        raise ValueError(f"{path.name}: found {len(score_columns)} score columns; set input.score_column")
    records = []
    code_map = {int(k): str(v) for k, v in opts["code_map"].items()}
    for i, row in enumerate(rows[table_index + 1:], table_index + 2):
        if not row or not any(cell.strip() for cell in row):
            continue
        if len(row) <= max(score_column, *[lookup[k] for k in required]):
            raise ValueError(f"{path.name}:{i}: incomplete data row")
        try:
            elapsed = float(row[lookup["time from start"]])
            if not math.isfinite(elapsed):
                raise ValueError("nonfinite elapsed time")
            stamp = _local_timestamp(row[lookup["date"]].strip() + " " + row[lookup["time"]].strip(), time["timezone"])
        except (ValueError, TypeError) as exc:
            raise ValueError(f"{path.name}:{i}: invalid timestamp ({exc})") from exc
        try:
            number = float(row[score_column])
            code = int(number) if math.isfinite(number) and number.is_integer() else None
        except ValueError:
            code = None
        if code not in code_map and opts["unknown_code_policy"] == "error":
            raise ValueError(f"{path.name}:{i}: unrecognized score code {row[score_column]!r}")
        state = code_map.get(code, "UNKNOWN")
        serial = None
        if "time stamp" in lookup:
            try:
                serial = float(row[lookup["time stamp"]])
            except (ValueError, IndexError):
                pass
        records.append(dict(row_number=i, raw_code=code, state=state, elapsed=elapsed, timestamp=stamp, serial=serial))
    if len(records) < 2:
        raise ValueError(f"{path.name}: need at least two timestamps to infer epoch duration")
    elapsed = np.array([r["elapsed"] for r in records], dtype=float)
    delta = np.diff(elapsed)
    tolerance = time["epoch_tolerance_seconds"]
    if np.any(delta <= tolerance):
        raise ValueError(f"{path.name}: duplicate or decreasing Time from Start")
    # The shortest observed step must itself match the expected epoch. This
    # deliberately rejects an ambiguous all-20s export configured as 10s.
    epoch = float(np.min(delta))
    expected = time["expected_epoch_seconds"]
    if expected is not None and abs(epoch - expected) > tolerance:
        raise ValueError(f"{path.name}: inferred epoch {epoch:g}s differs from expected {expected:g}s")
    # Use the validated expected grid to avoid tiny float noise accumulating.
    epoch = float(expected) if expected is not None else float(np.median(delta[np.abs(delta - epoch) <= tolerance]))
    multiples = np.rint(delta / epoch)
    if np.any(np.abs(delta - multiples * epoch) > tolerance):
        raise ValueError(f"{path.name}: timestamp differences are not integer multiples of {epoch:g}s")
    observed_relative = elapsed - elapsed[0]
    relative = np.rint(observed_relative / epoch) * epoch
    grid_residual = np.abs(observed_relative - relative)
    if np.any(grid_residual > tolerance):
        raise ValueError(f"{path.name}: timestamps drift off the validated epoch grid")
    wall_delta = np.array([(b["timestamp"] - a["timestamp"]).total_seconds() for a, b in zip(records, records[1:])])
    if np.any(np.abs(wall_delta - delta) > max(tolerance, 1.0)):
        raise ValueError(f"{path.name}: Date/Time and elapsed timestamps disagree")
    start = records[0]["timestamp"]
    header_start = _local_timestamp(header["start"][-1], time["timezone"]) if "start" in header else start
    header_end = _local_timestamp(header["end"][-1], time["timezone"]) if "end" in header else None
    header_count = int(header["count"][0]) if "count" in header else None
    if header_count is not None and header_count != len(records):
        raise ValueError(f"{path.name}: header Count={header_count}, actual score rows={len(records)}")
    if header_end is not None and header_end <= header_start:
        raise ValueError(f"{path.name}: header End must be after Start")
    label_end = time["epoch_label"] == "end"
    starts = relative - (epoch if label_end else 0.0)
    ends = starts + epoch
    header_start_s = (header_start - start).total_seconds()
    if time["final_epoch_policy"] == "clip_to_header_end":
        if header_end is None:
            raise ValueError(f"{path.name}: clip_to_header_end requires an End header")
        end_s = (header_end - start).total_seconds()
    else:
        end_s = float(ends[-1])
    if end_s <= 0:
        raise ValueError(f"{path.name}: no positive recording interval")
    identity = {k: item[k] for k in ("mouse_id", "raw_mouse_id", "condition", "session_id")}
    recording_id = hashlib.sha256(str(path).encode()).hexdigest()[:16]
    identity["recording_id"] = recording_id
    epoch_rows = []
    missing_count = 0
    prior_end = max(0.0, header_start_s)
    for i, rec in enumerate(records):
        a, b = max(float(starts[i]), header_start_s), min(float(ends[i]), end_s)
        a = min(max(a, header_start_s), end_s)
        b = max(a, b)
        if a > prior_end + tolerance:
            gap = a - prior_end
            missing_count += int(round(gap / epoch))
            epoch_rows.append(dict(**identity, row_number=None, raw_code=None, state="UNKNOWN", start_s=prior_end, end_s=a))
        epoch_rows.append(dict(**identity, row_number=rec["row_number"], raw_code=rec["raw_code"], state=rec["state"], start_s=a, end_s=b))
        prior_end = max(prior_end, b)
    if prior_end < end_s - tolerance:
        missing_count += int(round((end_s - prior_end) / epoch))
        epoch_rows.append(dict(**identity, row_number=None, raw_code=None, state="UNKNOWN", start_s=prior_end, end_s=end_s))
    epochs = pd.DataFrame(epoch_rows)
    epochs["start_local"] = start + pd.to_timedelta(epochs["start_s"], unit="s")
    epochs["end_local"] = start + pd.to_timedelta(epochs["end_s"], unit="s")
    serial_offsets = []
    for rec in records:
        if rec["serial"] is not None and math.isfinite(rec["serial"]):
            try:
                serial_date = pd.Timestamp("1899-12-30") + pd.to_timedelta(rec["serial"], unit="D")
                serial_offsets.append((rec["timestamp"].tz_localize(None) - serial_date).total_seconds())
            except (ValueError, OverflowError):
                # The serial field is a diagnostic, never a replacement for
                # the validated local clock and elapsed-time columns.
                pass
    qc = dict(recording_id=recording_id, **{k: item[k] for k in ("mouse_id", "raw_mouse_id", "condition", "session_id")},
              source_file=str(path), source_sha256=hashlib.sha256(raw).hexdigest(), n_rows=len(records),
              header_count=header_count, header_start=header_start.isoformat(),
              header_end=header_end.isoformat() if header_end is not None else None,
              first_timestamp=start.isoformat(), last_timestamp=records[-1]["timestamp"].isoformat(),
              epoch_seconds=epoch, maximum_elapsed_grid_residual_seconds=float(grid_residual.max()),
              header_start_offset_seconds=header_start_s,
              observed_end_seconds=end_s, final_epoch_policy=time["final_epoch_policy"], epoch_label=time["epoch_label"],
              terminal_zero_duration_rows=int(((epochs["end_s"] - epochs["start_s"]) <= 0).sum()),
              unknown_seconds=float((epochs.loc[epochs.state == "UNKNOWN", "end_s"] - epochs.loc[epochs.state == "UNKNOWN", "start_s"]).sum()),
              missing_epoch_count=missing_count, original_code_counts=dict(Counter(r["raw_code"] for r in records)),
              serial_time_offset_seconds=float(np.median(serial_offsets)) if serial_offsets else None,
              alias_applied=item["raw_mouse_id"] != item["mouse_id"])
    return Recording(path=path, recording_id=recording_id, mouse_id=item["mouse_id"], raw_mouse_id=item["raw_mouse_id"],
                     condition=item["condition"], session_id=item["session_id"], start=start,
                     epoch_seconds=epoch, end_seconds=end_s, epochs=epochs, qc=qc)


def load_recordings(config: dict, input_directory: Path | None = None) -> list[Recording]:
    """Load selected recordings; never infer ID aliases or concatenate sessions."""
    recordings = [_load_one(item, config) for item in _discover(config, input_directory)]
    if not config["time"]["allow_mixed_epochs"]:
        epochs = {r.epoch_seconds for r in recordings}
        if len(epochs) != 1:
            raise ValueError("Mixed epoch durations are disabled")
    return recordings
