"""Synthetic, shareable Sirenia fixtures with independently specified timings."""
from __future__ import annotations

from copy import deepcopy
from pathlib import Path

import pandas as pd
import pytest


@pytest.fixture
def config(tmp_path):
    return {
        "input": {
            "directory": str(tmp_path), "recursive": True, "glob": "*_scores.tsv",
            "filename_pattern": r"^(?P<mouse_id>[^_]+)_(?P<condition>.+)_scores\.tsv$",
            "manifest": None, "mouse_id_aliases": {}, "score_column": None,
            "condition_case": "lower", "unknown_code_policy": "error",
            "code_map": {1: "W", 129: "W", 2: "NR", 130: "NR", 3: "R", 131: "R", 255: "UNKNOWN"},
        },
        "time": {
            "timezone": "Asia/Seoul", "expected_epoch_seconds": 10,
            "epoch_tolerance_seconds": 0.1, "allow_mixed_epochs": False,
            "lights_on": "07:00", "lights_off": "19:00", "epoch_label": "start",
            "final_epoch_policy": "clip_to_header_end",
        },
        "analysis": {
            "window": {"basis": "recording", "start": None, "end": None},
            "bin_seconds": 3600, "bin_basis": "zt", "genuine_seconds": 30,
            "genuine_operator": ">=", "report_transitions": [
                "W_to_S", "S_to_W", "W_to_NR", "NR_to_W", "NR_to_R", "R_to_W", "R_to_NR"],
            "include_light_dark": True, "max_edge_loss_epochs": 1,
            "min_bin_coverage": 0.99,
        },
        "survival": {
            "enabled": True, "age_bin_seconds": 30, "bootstrap_samples": 0,
            "seed": 20261209, "minimum_mice_for_ci": 3, "time_resolved": True,
        },
        "comparison": {
            "enabled": True, "reference_condition": "sham", "paired": True,
            "min_mice": 5, "cox_min_events": 10, "multiple_testing": "benjamini_hochberg",
        },
        "output": {
            "directory": str(tmp_path / "results"), "formats": ["png"], "dpi": 72,
            "font_family": "Arial", "font_path": None, "group_error": "sem",
            "write_parquet": False, "figures": False, "report": True,
        },
        "events": {"path": None, "pre_seconds": 120, "post_seconds": 300, "bin_seconds": 10},
    }


@pytest.fixture
def write_scores():
    def write(path: Path, codes, *, start="2026-11-29 07:00:00", epoch=10,
              offsets=None, end_seconds=None, count_override=None):
        """Codes normally represent complete epochs; add one export endpoint row.

        When offsets are provided, rows are exactly the supplied point observations.
        This permits genuine missing epochs without synthesizing scores for gaps.
        """
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        timestamp = pd.Timestamp(start)
        if offsets is None:
            offsets = [i * epoch for i in range(len(codes) + 1)]
            row_codes = list(codes) + [codes[-1]]
        else:
            offsets, row_codes = list(offsets), list(codes)
        assert len(offsets) == len(row_codes)
        if end_seconds is None:
            end_seconds = offsets[-1]
        end = timestamp + pd.Timedelta(seconds=end_seconds)
        serial_origin = pd.Timestamp("1899-12-30")

        def serial(t):
            # Match the observed export's local-vs-serial distinction, without
            # assigning the numeric column as the pipeline's wall clock.
            return ((t - pd.Timedelta(hours=9)) - serial_origin).total_seconds() / 86400

        lines = [
            "Channels:\t1", f"Count:\t{count_override if count_override is not None else len(row_codes)}",
            f"Start:\t{serial(timestamp):.6f}\t{timestamp:%m/%d/%Y %H:%M:%S}",
            f"End:\t{serial(end):.6f}\t{end:%m/%d/%Y %H:%M:%S}",
            "Parameters\t4", "NonRem\t2", "REM\t3", "Unscored\t255", "Wake\t1", "",
            "Date\tTime\tTime Stamp\tTime from Start\tUser_0_Numeric",
        ]
        for seconds, code in zip(offsets, row_codes):
            t = timestamp + pd.Timedelta(seconds=seconds)
            lines.append(f"{t:%m/%d/%Y}\t{t:%H:%M:%S}\t{serial(t):.9f}\t{seconds:.6f}\t{code:.6e}\t")
        path.write_text("\n".join(lines) + "\n", encoding="utf-8")
        return path

    return write


@pytest.fixture
def analyze(config):
    from sleep_transition.io import load_recordings
    from sleep_transition.metrics import analyze_recordings

    def run(overrides=None):
        chosen = deepcopy(config)
        if overrides:
            for section, settings in overrides.items():
                chosen[section].update(settings)
        return analyze_recordings(load_recordings(chosen), chosen), chosen

    return run
