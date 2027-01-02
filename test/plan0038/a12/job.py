#!/usr/bin/env python3
"""SLURM executes a spooled copy. Launch exactly one controller at the submit root."""

import os
import sys
from pathlib import Path

entry = Path(os.environ["SLURM_SUBMIT_DIR"]) / "run.py"
if not entry.is_file() or not (entry.parent / "REVISION").is_file():
    raise SystemExit("submit from the unpacked plan0038-a12 directory")
os.execv(sys.executable, [sys.executable, str(entry), *sys.argv[1:]])
