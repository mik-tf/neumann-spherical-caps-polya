#!/usr/bin/env python3
"""Run code/verify_mpmath.py from the code/ directory (keeps verify_mpmath.py untouched)."""
import os
import runpy
from pathlib import Path

os.chdir(Path(__file__).resolve().parent)
runpy.run_path("verify_mpmath.py", run_name="__main__")
