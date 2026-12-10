"""A small real CLI run must produce readable downstream artifacts."""
from pathlib import Path
import subprocess
import sys

import openpyxl
import pandas as pd
import yaml

from sleep_transition.export import _redundant_phase_labels

PROJECT_ROOT = Path(__file__).resolve().parents[1]


def test_cli_runs_with_portable_paths_and_readable_workbooks(tmp_path, write_scores):
    inputs = tmp_path / "입력 folder"
    write_scores(inputs / "MouseA_baseline_scores.tsv", [1]*4 + [2]*3 + [3]*3 + [1]*4)
    events = tmp_path / "events.csv"
    events.write_text("mouse_id,condition,onset_seconds\nMouseA,baseline,40\n")
    config = tmp_path / "settings.yaml"
    config.write_text(yaml.safe_dump({
        "analysis": {"window": {"basis": "recording", "start": None, "end": None}},
        "survival": {"bootstrap_samples": 0},
        "events": {"path": str(events), "pre_seconds": 0, "post_seconds": 10},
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
    for name in ["transition_counts", "transition_rates", "timecourses", "survival",
                 "bout_distributions", "event_aligned"]:
        book = openpyxl.load_workbook(run / "prism" / f"{name}.xlsx", read_only=True)
        assert book.sheetnames == ["Prism"]
        rows = list(book.active.values)
        labels = [row[0] for row in rows]
        assert "README" in labels
        if name in {"transition_counts", "transition_rates"}:
            assert not any("D0 light" in row for row in rows)
        if name == "transition_counts":
            title = labels.index("count_raw_W_to_NR_whole")
            assert rows[title + 1][:2] == ("mouse_id", "baseline")
            assert rows[title + 2][:2] == ("MouseA", 1)
        if name == "event_aligned":
            title = labels.index("XY_W_to_NR")
            assert rows[title + 1][:2] == ("relative_time_s", "baseline|MouseA")
            assert rows[title + 2][:2] == (0, 1)
        book.close()
    metrics = pd.read_csv(run / "data" / "metrics_long.tsv", sep="\t")
    assert {"raw", "genuine_source", "genuine_both"} <= set(metrics["mode"])
    assert set(metrics.mouse_id) == {"MouseA"}
    saved = yaml.safe_load((run / "run_info" / "config_used.yaml").read_text())
    assert saved["analysis"]["genuine_operator"] == ">="


def test_distinct_phase_windows_remain_available(tmp_path, write_scores, analyze):
    write_scores(tmp_path / "A_baseline_scores.tsv", [1, 2, 2, 1])
    bundle, _ = analyze()
    assert _redundant_phase_labels(bundle.windows) == {"D0 light"}

    write_scores(tmp_path / "B_baseline_scores.tsv", [1, 2, 2, 1], start="2026-11-29 18:59:40")
    bundle, _ = analyze()
    assert {"D0 light", "D0 dark"} <= set(bundle.windows.bin_label)
    assert _redundant_phase_labels(bundle.windows) == set()
