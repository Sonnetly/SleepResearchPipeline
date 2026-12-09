"""Validated experiment settings and portable YAML/JSON loading."""
from __future__ import annotations

import copy
import json
import re
from pathlib import Path, PureWindowsPath
from typing import Literal
from zoneinfo import ZoneInfo, ZoneInfoNotFoundError

import yaml
from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator


TRANSITIONS = ["W_to_S", "S_to_W", "W_to_NR", "NR_to_W", "NR_to_R", "R_to_W", "R_to_NR"]
ALL_TRANSITIONS = TRANSITIONS + ["W_to_R"]


class StrictModel(BaseModel):
    model_config = ConfigDict(extra="forbid", validate_default=True, allow_inf_nan=False)


class InputConfig(StrictModel):
    directory: str = "./scores"
    recursive: bool = True
    glob: str = "*_scores.tsv"
    filename_pattern: str = r"^(?P<mouse_id>[^_]+)_(?P<condition>.+)_scores\.tsv$"
    manifest: str | None = None
    mouse_id_aliases: dict[str, str] = Field(default_factory=dict)
    score_column: str | None = None
    condition_case: Literal["lower", "preserve"] = "lower"
    unknown_code_policy: Literal["error", "unknown"] = "error"
    code_map: dict[int, Literal["W", "NR", "R", "UNKNOWN"]] = Field(
        default_factory=lambda: {1: "W", 129: "W", 2: "NR", 130: "NR", 3: "R", 131: "R", 255: "UNKNOWN"}
    )

    @field_validator("filename_pattern")
    @classmethod
    def valid_pattern(cls, value: str) -> str:
        try:
            regex = re.compile(value)
        except re.error as exc:
            raise ValueError(f"Invalid filename_pattern: {exc}") from exc
        if not {"mouse_id", "condition"}.issubset(regex.groupindex):
            raise ValueError("filename_pattern needs named groups mouse_id and condition")
        return value

    @field_validator("mouse_id_aliases")
    @classmethod
    def valid_aliases(cls, value: dict[str, str]) -> dict[str, str]:
        for raw, canonical in value.items():
            if not raw.strip() or not canonical.strip():
                raise ValueError("Mouse ID aliases must be non-empty")
            if canonical in value and value[canonical] != canonical:
                raise ValueError("Alias chains are ambiguous; map each raw ID directly to its final ID")
        return value


def _clock_seconds(value: str) -> float:
    if not re.fullmatch(r"\d{2}:\d{2}(?::\d{2}(?:\.\d+)?)?", value):
        raise ValueError("Time must be HH:MM or HH:MM:SS")
    parts = [float(x) for x in value.split(":")]
    h, m = parts[:2]
    s = parts[2] if len(parts) > 2 else 0.0
    if not (0 <= h < 24 and 0 <= m < 60 and 0 <= s < 60):
        raise ValueError("Clock time outside 00:00:00–23:59:59")
    return h * 3600 + m * 60 + s


class TimeConfig(StrictModel):
    timezone: str = "Asia/Seoul"
    expected_epoch_seconds: float | None = Field(10, gt=0)
    epoch_tolerance_seconds: float = Field(0.1, ge=0)
    allow_mixed_epochs: bool = False
    lights_on: str = "07:00"
    lights_off: str = "19:00"
    epoch_label: Literal["start", "end"] = "start"
    final_epoch_policy: Literal["clip_to_header_end", "full_last_epoch"] = "clip_to_header_end"

    @field_validator("timezone")
    @classmethod
    def valid_zone(cls, value: str) -> str:
        try:
            ZoneInfo(value)
        except ZoneInfoNotFoundError as exc:
            raise ValueError(f"Unknown timezone {value}; install tzdata if needed") from exc
        return value

    @field_validator("lights_on", "lights_off")
    @classmethod
    def valid_clock(cls, value: str) -> str:
        _clock_seconds(value)
        return value

    @model_validator(mode="after")
    def distinct_lights(self):
        if self.lights_on == self.lights_off:
            raise ValueError("lights_on and lights_off must differ")
        if self.expected_epoch_seconds is not None and self.epoch_tolerance_seconds >= self.expected_epoch_seconds / 2:
            raise ValueError("epoch_tolerance_seconds must be less than half the expected epoch")
        return self


class WindowConfig(StrictModel):
    basis: Literal["zt", "recording", "clock"] = "zt"
    start: float | str | None = 0
    end: float | str | None = 3

    @model_validator(mode="after")
    def valid_window(self):
        if self.basis == "clock":
            if not isinstance(self.start, str) or not isinstance(self.end, str):
                raise ValueError("Clock window start/end must be HH:MM[:SS] strings")
            _clock_seconds(self.start)
            _clock_seconds(self.end)
            if self.start == self.end:
                raise ValueError("Clock window start and end must differ")
        elif self.basis == "zt":
            if self.start is None or self.end is None:
                raise ValueError("ZT window requires numeric start/end in hours")
            try:
                self.start, self.end = float(self.start), float(self.end)
            except (TypeError, ValueError) as exc:
                raise ValueError("ZT window uses numeric hours") from exc
            if self.end <= self.start:
                raise ValueError("ZT end must be greater than start; use e.g. 22 to 26 across midnight")
        else:
            self.start = None if self.start is None else float(self.start)
            self.end = None if self.end is None else float(self.end)
            if self.start is not None and self.end is not None and self.end <= self.start:
                raise ValueError("Recording window end must exceed start (seconds)")
        return self


class AnalysisConfig(StrictModel):
    window: WindowConfig = Field(default_factory=WindowConfig)
    bin_seconds: float = Field(3600, gt=0)
    bin_basis: Literal["zt", "recording"] = "zt"
    genuine_seconds: float = Field(30, gt=0)
    genuine_operator: Literal[">=", ">"] = ">="
    report_transitions: list[str] = Field(default_factory=lambda: TRANSITIONS.copy())
    include_light_dark: bool = True
    max_edge_loss_epochs: float = Field(1, ge=0)
    min_bin_coverage: float = Field(0.99, ge=0, le=1)

    @field_validator("report_transitions")
    @classmethod
    def valid_transitions(cls, value: list[str]) -> list[str]:
        if not value or len(value) != len(set(value)):
            raise ValueError("report_transitions must be non-empty and unique")
        if set(value) - set(ALL_TRANSITIONS):
            raise ValueError(f"Unsupported transitions: {sorted(set(value) - set(ALL_TRANSITIONS))}")
        return value


class SurvivalConfig(StrictModel):
    enabled: bool = True
    age_bin_seconds: float = Field(30, gt=0)
    bootstrap_samples: int = Field(200, ge=0)
    seed: int = Field(20261209, ge=0)
    minimum_mice_for_ci: int = Field(3, ge=2)
    time_resolved: bool = True


class ComparisonConfig(StrictModel):
    enabled: bool = True
    reference_condition: str = "sham"
    paired: bool = True
    min_mice: int = Field(5, ge=3)
    cox_min_events: int = Field(10, ge=2)
    multiple_testing: Literal["benjamini_hochberg", "holm", "none"] = "benjamini_hochberg"


class OutputConfig(StrictModel):
    directory: str = "./results"
    formats: list[Literal["png", "pdf", "svg"]] = Field(default_factory=lambda: ["png", "pdf", "svg"])
    dpi: int = Field(300, ge=72, le=1200)
    font_family: str = "Arial"
    font_path: str | None = None
    group_error: Literal["sem"] = "sem"
    write_parquet: bool = True
    figures: bool = True
    report: bool = True
    bout_duration_bin_edges_seconds: list[float | None] = Field(
        default_factory=lambda: [0, 20, 60, 300, 600, 1200, 1800, None]
    )

    @field_validator("bout_duration_bin_edges_seconds")
    @classmethod
    def valid_duration_bins(cls, value: list[float | None]) -> list[float | None]:
        if len(value) < 2 or value[0] is None or value[0] < 0:
            raise ValueError("Bout duration bins need >=2 edges starting at a non-negative number")
        if any(v is None for v in value[:-1]):
            raise ValueError("Only the final bout-duration bin edge may be null (infinity)")
        finite = [v for v in value if v is not None]
        if any(b <= a for a, b in zip(finite, finite[1:])):
            raise ValueError("Bout duration bin edges must increase")
        return value

    @field_validator("formats")
    @classmethod
    def unique_formats(cls, value: list[str]) -> list[str]:
        if not value or len(value) != len(set(value)):
            raise ValueError("output.formats must be non-empty and unique")
        return value


class EventsConfig(StrictModel):
    path: str | None = None
    pre_seconds: float = Field(120, ge=0)
    post_seconds: float = Field(300, gt=0)
    bin_seconds: float = Field(10, gt=0)


class PipelineConfig(StrictModel):
    schema_version: Literal["1.0"] = "1.0"
    input: InputConfig = Field(default_factory=InputConfig)
    time: TimeConfig = Field(default_factory=TimeConfig)
    analysis: AnalysisConfig = Field(default_factory=AnalysisConfig)
    survival: SurvivalConfig = Field(default_factory=SurvivalConfig)
    comparison: ComparisonConfig = Field(default_factory=ComparisonConfig)
    output: OutputConfig = Field(default_factory=OutputConfig)
    events: EventsConfig = Field(default_factory=EventsConfig)


def default_config() -> dict:
    return PipelineConfig().model_dump(mode="python")


def deep_merge(base: dict, override: dict) -> dict:
    result = copy.deepcopy(base)
    for key, value in override.items():
        if isinstance(value, dict) and isinstance(result.get(key), dict):
            result[key] = deep_merge(result[key], value)
        else:
            result[key] = copy.deepcopy(value)
    return result


_PATH_KEYS = [("input", "directory"), ("input", "manifest"), ("output", "directory"),
              ("output", "font_path"), ("events", "path")]


def _resolve_paths(data: dict, base: Path) -> dict:
    result = copy.deepcopy(data)
    for section, key in _PATH_KEYS:
        value = result.get(section, {}).get(key)
        if not value:
            continue
        value = str(value)
        # Preserve explicit Windows paths when reading a Windows experiment
        # profile on Linux. CLI --input provides a local override in that case.
        if PureWindowsPath(value).is_absolute() and not Path(value).is_absolute():
            resolved = value
        else:
            resolved = str((base / Path(value).expanduser()).resolve())
        result[section][key] = resolved
    return result


def _read_config(path: Path, stack: tuple[Path, ...] = ()) -> dict:
    path = path.expanduser().resolve()
    if path in stack:
        raise ValueError(f"Config inheritance cycle: {path}")
    if not path.is_file():
        raise ValueError(f"Config file does not exist: {path}")
    content = path.read_text(encoding="utf-8-sig")
    raw = json.loads(content) if path.suffix.lower() == ".json" else yaml.safe_load(content)
    if raw is None:
        raw = {}
    if not isinstance(raw, dict):
        raise ValueError("Config must be a YAML/JSON mapping")
    inherited = raw.pop("inherits", None)
    base = _read_config(path.parent / inherited, stack + (path,)) if inherited else {}
    return deep_merge(base, _resolve_paths(raw, path.parent))


def load_config(path: str | Path | None = None, *, input_directory: str | Path | None = None,
                output_directory: str | Path | None = None, overrides: dict | None = None) -> dict:
    """Resolve inheritance, validate keys/types and return the engine's dict.

    Explicit relative paths in config resolve against that file; CLI paths
    resolve against the current working directory. Defaults also use cwd.
    """
    data = _resolve_paths(default_config(), Path.cwd())
    if path is not None:
        data = deep_merge(data, _read_config(Path(path)))
    if overrides:
        data = deep_merge(data, overrides)
    if input_directory is not None:
        data["input"]["directory"] = str(Path(input_directory).expanduser().resolve())
    if output_directory is not None:
        data["output"]["directory"] = str(Path(output_directory).expanduser().resolve())
    validated = PipelineConfig.model_validate(data).model_dump(mode="python")
    if validated["input"]["condition_case"] == "lower":
        validated["comparison"]["reference_condition"] = validated["comparison"]["reference_condition"].lower()
    return validated


def write_default_config(path: str | Path) -> Path:
    path = Path(path)
    if path.exists():
        raise ValueError(f"Refusing to overwrite config: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("# Sleep transition settings; relative paths are relative to this file.\n"
                    + yaml.safe_dump(default_config(), allow_unicode=True, sort_keys=False), encoding="utf-8")
    return path
