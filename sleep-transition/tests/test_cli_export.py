"""A small real CLI run must produce readable downstream artifacts."""
from pathlib import Path
import subprocess
import sys

import openpyxl
import pandas as pd
import yaml

PROJECT_ROOT = Path(__file__).resolve().parents[1]


def test_cli_runs_with_portable_paths_and_readable_workbooks(tmp_path, write_scores):
    inputs = tmp_path / "입력 folder"
    write_scores(inputs / "MouseA_baseline_scores.tsv", [1]*4 + [2]*3 + [3]*3 + [1]*4)
    config = tmp_path / "settings.yaml"
    config.write_text(yaml.safe_dump({
        "analysis": {"window": {"basis": "recording", "start": None, "end": None}},
        "survival": {"bootstrap_samples": 0},
        "comparison": {"enabled": False},
        "output": {"figures": False, "write_parquet": False},
    }), encoding="utf-8")
    result_root = tmp_path / "결과 folder"
    result = subprocess.run([
        sys.executable, "-m", "sleep_transition", "run", "--input", str(inputs),
        "--config", str(config), "--output", str(result_root),
    ], cwd=PROJECT_ROOT, capture_output=True, text=True)
    assert result.returncode == 0, result.stdout + "\n" + result.stderr
    runs = [p for p in result_root.iterdir() if p.is_dir()]
    assert len(runs) == 1
    run = runs[0]
    assert (run / "report.html").is_file()
    assert (run / "summary.xlsx").is_file()
    for name in ["transition_counts.xlsx", "transition_rates.xlsx", "timecourses.xlsx", "survival.xlsx", "bout_distributions.xlsx"]:
        book = openpyxl.load_workbook(run / "prism" / name, read_only=True)
        assert len(book.sheetnames) >= 1
        assert all(len(sheet) <= 31 for sheet in book.sheetnames)
        book.close()
    metrics = pd.read_csv(run / "data" / "metrics_long.tsv", sep="\t")
    assert {"raw", "genuine_source", "genuine_both"} <= set(metrics["mode"])
    assert set(metrics.mouse_id) == {"MouseA"}
    saved = yaml.safe_load((run / "run_info" / "config_used.yaml").read_text())
    assert saved["analysis"]["genuine_operator"] == ">="
