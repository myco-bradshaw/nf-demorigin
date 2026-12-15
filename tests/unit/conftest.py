"""Unit tests for the scripts in bin/. Run from the repository root:  python -m pytest tests/unit -q"""
import os
import shutil
import subprocess
import sys

import pytest

BIN = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "bin"))
sys.path.insert(0, BIN)


def run_script(name, *args, check=True):
    """Run a bin/ script with the current interpreter (as Nextflow would, via its shebang)."""
    p = subprocess.run([sys.executable, os.path.join(BIN, name), *map(str, args)],
                       capture_output=True, text=True)
    if check and p.returncode != 0:
        raise AssertionError(f"{name} failed ({p.returncode}):\n{p.stdout}\n{p.stderr}")
    return p


def needs(tool):
    return pytest.mark.skipif(shutil.which(tool) is None, reason=f"{tool} not on PATH")


@pytest.fixture
def tmp(tmp_path):
    return tmp_path
