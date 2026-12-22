#!/usr/bin/env python3
"""Run bin/refine_populations.py from a finished run's folder (the pipeline also runs it itself with
--refine_populations auto or --refine_populations <previous run>). Same options; see that file."""
import os
import runpy
import sys

sys.argv[0] = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "bin", "refine_populations.py")
runpy.run_path(sys.argv[0], run_name="__main__")
