#!/usr/bin/env python3
"""Run the installed RSeQC script with a reproducible CPython integer seed."""

import random
import runpy
import sys

seed, script, *args = sys.argv[1:]
random.seed(int(seed))
sys.argv[:] = [script, *args]
runpy.run_path(script, run_name="__main__")
