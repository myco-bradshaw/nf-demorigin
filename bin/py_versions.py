#!/usr/bin/env python3
"""Print 'name: version' YAML lines (4-space indented) for python packages,
for inclusion in a module's versions.yml.   usage: py_versions.py python numpy moments"""
import importlib
import importlib.metadata as md
import platform
import sys

DIST = {"moments": "moments-popgen", "dadi": "dadi", "gadma": "gadma", "yaml": "PyYAML"}

for name in sys.argv[1:]:
    if name == "python":
        v = platform.python_version()
    else:
        v = None
        try:
            v = md.version(DIST.get(name, name))   # installed distribution version first
        except Exception:
            pass
        if not v or v == "unknown":
            try:
                v = getattr(importlib.import_module(name), "__version__", None)
            except Exception:
                pass
        if not v or v == "unknown":
            v = "not installed"
    print(f"    {name}: {v}")
