"""Orchestration, provenance and complete-run delivery."""
from __future__ import annotations

from datetime import datetime, timezone
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import shutil
import tempfile
import traceback
from zoneinfo import ZoneInfo

import numpy as np
import pandas as pd
import yaml

from . import __version__
from .config import PipelineConfig
from .models import AnalysisBundle


def _json_value(value):
    if isinstance(value, dict):
        return {str(k): _json_value(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_json_value(v) for v in value]
    if isinstance(value, (Path, datetime, pd.Timestamp)):
        return str(value)
    if isinstance(value, np.generic):
        value = value.item()
    if value is None or value is pd.NA:
        return None
    if isinstance(value, float) and not np.isfinite(value):
        return None
    return value


def write_json(path: Path, data) -> None:
    path.write_text(json.dumps(_json_value(data), ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def inspect_inputs(config: dict) -> AnalysisBundle:
    """Run the same parser/coverage rules as analysis without output mutations."""
    from .io import load_recordings
    from .metrics import analyze_recordings
    config = PipelineConfig.model_validate(config).model_dump(mode="python")
    return analyze_recordings(load_recordings(config), config)


def _provenance(bundle: AnalysisBundle, config: dict, run_dir: Path) -> dict:
    info = run_dir / "run_info"
    info.mkdir(parents=True, exist_ok=True)
    (info / "config_used.yaml").write_text(yaml.safe_dump(config, allow_unicode=True, sort_keys=False), encoding="utf-8")
    manifest = []
    for recording in bundle.recordings:
        manifest.append({"recording_id": recording.recording_id, "mouse_id": recording.mouse_id,
                         "raw_mouse_id": recording.raw_mouse_id, "condition": recording.condition,
                         "session_id": recording.session_id, "path": str(recording.path),
                         "sha256": file_sha256(recording.path), "epoch_seconds": recording.epoch_seconds,
                         "start_local": str(recording.start), "end_seconds": recording.end_seconds})
    pd.DataFrame(manifest).to_csv(info / "input_manifest.tsv", sep="\t", index=False)
    bundle.qc.to_csv(info / "qc.tsv", sep="\t", index=False)
    versions = {"python": platform.python_version(), "platform": platform.platform(),
                "sleep_transition": __version__}
    for name in ["numpy", "pandas", "scipy", "matplotlib", "openpyxl", "lifelines", "statsmodels", "pydantic", "PyYAML", "pyarrow"]:
        try:
            versions[name] = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            versions[name] = "not_installed"
    write_json(info / "software_versions.json", versions)
    source_root = Path(__file__).resolve().parent
    write_json(info / "code_sha256.json", {p.name: file_sha256(p) for p in sorted(source_root.glob("*.py"))})
    for section, key, filename in [("input", "manifest", "input_manifest_source"), ("events", "path", "events_source")]:
        source = config[section].get(key)
        if source and Path(source).is_file():
            suffix = Path(source).suffix
            shutil.copy2(source, info / (filename + suffix))
    definitions = source_root.parent / "references" / "definitions.md"
    if not definitions.is_file():
        definitions = source_root / "resources" / "definitions.md"
    if definitions.is_file():
        shutil.copy2(definitions, info / "definitions.md")
    return {"started_at_utc": datetime.now(timezone.utc).isoformat(), "input_count": len(manifest),
            "mouse_count": len({m["mouse_id"] for m in manifest}),
            "config_sha256": hashlib.sha256(json.dumps(config, sort_keys=True).encode()).hexdigest(),
            "random_seed": config["survival"]["seed"], "version": __version__}


def run_pipeline(config: dict) -> Path:
    """Execute one complete run; existing results are never overwritten."""
    config = PipelineConfig.model_validate(config).model_dump(mode="python")
    os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "sleep-transition-matplotlib"))
    from .io import load_recordings
    from .metrics import analyze_recordings
    # Validate inputs before creating a result directory.
    bundle = analyze_recordings(load_recordings(config), config)
    root = Path(config["output"]["directory"]).expanduser().resolve()
    root.mkdir(parents=True, exist_ok=True)
    timestamp = datetime.now(ZoneInfo("Asia/Seoul")).strftime("%Y%m%d_%H%M%S")
    short_hash = hashlib.sha256(json.dumps(config, sort_keys=True).encode()).hexdigest()[:8]
    run_dir = root / f"run_{timestamp}_{short_hash}"
    suffix = 1
    while run_dir.exists():
        run_dir = root / f"run_{timestamp}_{short_hash}_{suffix:02d}"
        suffix += 1
    run_dir.mkdir()
    try:
        status = _provenance(bundle, config, run_dir)
        status["status"] = "running"
        write_json(run_dir / "run_info" / "run_status.json", status)
        from .survival import analyze_survival
        from .statistics import analyze_comparisons
        from .export import write_outputs
        from .plotting import create_figures
        from .report import write_report
        from .event_analysis import analyze_events, write_event_outputs

        survival_tables = analyze_survival(bundle, config)
        statistics_tables = analyze_comparisons(bundle, survival_tables, config)
        event_tables = analyze_events(bundle, config)
        artifacts = write_outputs(bundle, survival_tables, statistics_tables, config, run_dir)
        figures = create_figures(bundle, survival_tables, statistics_tables, config, run_dir) if config["output"]["figures"] else []
        event_artifacts, event_figures = write_event_outputs(event_tables, config, run_dir)
        artifacts.update(event_artifacts)
        figures.extend(event_figures)
        if config["output"]["report"]:
            artifacts["report"] = write_report(bundle, survival_tables, statistics_tables, config,
                                                run_dir, figures, artifacts)
        status.update({"status": "complete", "finished_at_utc": datetime.now(timezone.utc).isoformat(),
                       "n_bouts": len(bundle.bouts), "n_transitions": len(bundle.transitions),
                       "n_metric_rows": len(bundle.metrics), "n_figures": len(figures),
                       "artifacts": {k: str(v.relative_to(run_dir)) if isinstance(v, Path) and v.is_relative_to(run_dir) else str(v)
                                     for k, v in artifacts.items()}})
        write_json(run_dir / "run_info" / "run_status.json", status)
        (run_dir / ".complete").write_text(status["finished_at_utc"] + "\n", encoding="utf-8")
        return run_dir
    except Exception as exc:
        write_json(run_dir / "run_info" / "run_status.json",
                   {"status": "failed", "error": str(exc), "error_type": type(exc).__name__,
                    "traceback": traceback.format_exc()})
        raise RuntimeError(f"Run failed; diagnostics retained in {run_dir}: {exc}") from exc
