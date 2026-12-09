"""Command-line interface for inspect, run and init-config."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

from . import __version__
from .config import load_config, write_default_config


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="sleep-transition", description="Sirenia sleep-state transition pipeline")
    parser.add_argument("--version", action="version", version=__version__)
    sub = parser.add_subparsers(dest="command", required=True)
    init = sub.add_parser("init-config", help="Write an editable default YAML config")
    init.add_argument("--output", required=True, type=Path)
    for command in ["inspect", "run"]:
        child = sub.add_parser(command, help="Check input/QC" if command == "inspect" else "Create all analysis outputs")
        child.add_argument("--input", type=Path, help="Input folder (overrides input.directory)")
        child.add_argument("--config", type=Path, help="YAML or JSON config")
        child.add_argument("--output", type=Path, help="Result root; inspect writes QC here if provided")
        child.add_argument("--debug", action="store_true", help="Show traceback on failure")
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        if args.command == "init-config":
            print(write_default_config(args.output).resolve())
            return 0
        config = load_config(args.config, input_directory=args.input,
                             output_directory=args.output if args.command == "run" else None)
        if args.command == "inspect":
            from .pipeline import inspect_inputs, write_json
            bundle = inspect_inputs(config)
            candidates = ["recording_id", "mouse_id", "condition", "n_rows", "epoch_seconds",
                          "coverage", "valid_seconds", "missing_start_seconds", "missing_end_seconds", "status"]
            cols = [c for c in candidates if c in bundle.qc.columns]
            print(bundle.qc[cols].to_string(index=False))
            conditions = sorted({r.condition for r in bundle.recordings})
            print(f"\n{len(bundle.recordings)} recording(s), {len({r.mouse_id for r in bundle.recordings})} mouse/mice; conditions: {', '.join(conditions)}")
            print("Endpoint policy:", config["time"]["final_epoch_policy"])
            print("Genuine:", config["analysis"]["genuine_operator"], config["analysis"]["genuine_seconds"], "seconds")
            if args.output:
                out = args.output.expanduser().resolve()
                out.mkdir(parents=True, exist_ok=True)
                # These are a small preflight bundle, not completed analysis results.
                bundle.qc.to_csv(out / "qc.tsv", sep="\t", index=False)
                write_json(out / "inspection.json", {"config": config, "qc": bundle.qc.to_dict("records")})
                print("Preflight files:", out)
            return 0
        from .pipeline import run_pipeline
        print(run_pipeline(config))
        return 0
    except Exception as exc:
        if getattr(args, "debug", False):
            raise
        print(f"Error: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
