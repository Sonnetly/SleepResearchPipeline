#!/usr/bin/env python3
"""Run the bundled package without requiring an editable installation.

Dependencies must already be installed in the selected Python environment.
"""
from pathlib import Path
import sys

PROJECT_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT_ROOT))

from sleep_transition.cli import main

if __name__ == "__main__":
    raise SystemExit(main())
