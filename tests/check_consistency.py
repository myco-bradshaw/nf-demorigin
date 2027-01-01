#!/usr/bin/env python3
"""Static consistency checks for the pipeline (run from the repository root; exit 1 on any problem):
  * every param in nextflow.config is in nextflow_schema.json and vice versa, and every params.X used
    in the code is declared;
  * bin/demorigin_version.py matches manifest.version;
  * every module has an environment.yml, a stub and emits versions.yml;
  * every bin/ script answers --version;
  * the documentation names every parameter, results folder and workbook sheet, and no option that does not exist;
  * pyflakes is clean (if installed).
    python tests/check_consistency.py
"""
import glob
import json
import os
import re
import subprocess
import sys

problems = []
ROOT = "."   # run from the repository root
cfg = open("nextflow.config").read()
blk = cfg[cfg.index("params {"):]
blk = blk[:re.search(r"\n}\n", blk).start()]
declared = set(re.findall(r"^\s{4}(\w+)\s*=", blk, re.M))
schema = json.load(open("nextflow_schema.json"))
in_schema = set()
for d in schema.get("$defs", schema.get("definitions", {})).values():
    in_schema |= set(d.get("properties", {}))
used = set()
for f in glob.glob("**/*.nf", recursive=True) + glob.glob("conf/*.config") + ["nextflow.config"]:
    used |= set(re.findall(r"params\.(\w+)\b(?!\s*[\{\(])", open(f).read()))   # not params.method(...)
used -= {"findAll", "collect", "each", "yaml", "json"}   # Groovy map methods; params.yaml / .json file names in messages
for name, s in (("declared but not in schema", declared - in_schema), ("in schema but not declared", in_schema - declared),
                ("used but not declared", used - declared)):
    if s:
        problems.append(f"params {name}: {sorted(s)}")

m = re.search(r"version\s*=\s*'([^']+)'", cfg[cfg.index("manifest"):])
sys.path.insert(0, "bin")
from demorigin_version import VERSION  # noqa: E402
if not m or m.group(1) != VERSION:
    problems.append(f"manifest.version {m and m.group(1)} != bin/demorigin_version.py {VERSION}")

for mod in sorted(glob.glob("modules/local/*/main.nf")):
    d, txt = os.path.dirname(mod), open(mod).read()
    if not os.path.exists(os.path.join(d, "environment.yml")):
        problems.append(f"{d}: no environment.yml")
    if "stub:" not in txt:
        problems.append(f"{d}: no stub block")
    # the heredoc's end marker at column 0: bash's <<- strips tabs only, and Nextflow strips the script's indent
    # only when every line keeps it (else versions.yml swallows an indented END_VERSIONS and is no YAML)
    if re.search(r"^[ \t]+END_VERSIONS\s*$", txt, re.M):
        problems.append(f"{d}: END_VERSIONS must start at column 0")
    if 'emit: versions' not in txt.replace(" ", "").replace("emit:versions", "emit: versions"):
        problems.append(f"{d}: does not emit versions")

for f in sorted(glob.glob("bin/*.py")):
    if os.path.basename(f) in ("py_versions.py", "demorigin_version.py", "demorigin_io.py", "structure_io.py"):
        continue
    r = subprocess.run([sys.executable, f, "--version"], capture_output=True, text=True)
    if r.returncode != 0 or VERSION not in (r.stdout + r.stderr):
        problems.append(f"{f} --version failed or wrong version: {(r.stdout + r.stderr).strip()[:120]}")

try:
    r = subprocess.run([sys.executable, "-m", "pyflakes", *glob.glob("bin/*.py"), *glob.glob("tests/*.py")],
                       capture_output=True, text=True)
    if r.returncode != 0 and "No module named pyflakes" not in r.stderr:
        problems.append("pyflakes:\n" + r.stdout.strip())
except FileNotFoundError:
    pass

# docs/parameters.md is generated from the schema: every schema parameter must be in it
_pdoc = open("docs/parameters.md").read()
_missing = [k for g in json.load(open("nextflow_schema.json"))["$defs"].values() for k in g["properties"]
            if f"| `{k}` |" not in _pdoc]
if _missing:
    problems.append("docs/parameters.md is out of date (missing " + ", ".join(_missing[:5]) +
                    "): run nf-core pipelines schema docs --output docs/parameters.md --force --format markdown .")

_stale = sorted(set(re.findall(r"^\| `(\w+)` \|", _pdoc, re.M)) - in_schema)
if _stale:
    problems.append("docs/parameters.md lists parameters that no longer exist: " + ", ".join(_stale))

# options named in the documentation must exist (pipeline parameters, or options of the scripts the text shows)
_opts = set()
for f in glob.glob("scripts/*.py") + glob.glob("power/*.py") + glob.glob("tests/*.py") + glob.glob("bin/*.py"):
    _opts |= set(re.findall(r"[\"']--([a-zA-Z][\w-]*)", open(f).read()))
_opts |= {"help_full", "help", "wrap", "mem", "account", "jobid", "overlap", "check", "SnpGap", "force", "format", "markdown", "output", "nextflow",
          "sample-ploidy"}
for f in ["README.md", "docs/usage.md", "docs/methods.md", "docs/output.md", "assets/params_template.yml"]:
    _gone = sorted({o for o in re.findall(r"(?<![\w-])--([a-zA-Z][\w-]*)", open(f).read())} - in_schema - _opts)
    if _gone:
        problems.append(f"{f} names options that do not exist: " + ", ".join("--" + o for o in _gone))

# every results folder and workbook sheet is described in docs/output.md
_odoc = open("docs/output.md").read()
_mcfg = open("conf/modules.config").read()
_own = {p for m in re.finditer(r"withName:\s*'([^']+)'\s*\{(.*?)\n    \}", _mcfg, re.S) if "publishDir" in m[2] for p in m[1].split("|")}
_procs = {p for f in glob.glob("modules/*/*/main.nf") + glob.glob("modules/*/*/*/main.nf") for p in re.findall(r"^process (\w+)", open(f).read(), re.M)}
_dirs = set(re.findall(r"params\.outdir\}/([\w.-]+)", _mcfg)) | {p.lower() for p in _procs - _own}
_dirs = sorted(d for d in _dirs if f"{d}/" not in _odoc)
if _dirs:
    problems.append("results folders missing from docs/output.md (or a step that publishes files nobody asked for; see conf/modules.config): "
                    + ", ".join(_dirs))
_sheets = [s for s in re.findall(r'^    "([A-Z][A-Za-z0-9_]*)": \(', open("bin/export_results.py").read(), re.M) if s not in _odoc]
if _sheets:
    problems.append("workbook sheets missing from docs/output.md: " + ", ".join(_sheets))

# the prebuilt-image config must be generated from assets/containers.json (stale images are only reported)
import subprocess  # noqa: E402
r = subprocess.run([sys.executable, ".github/scripts/containers_config.py", "check"], capture_output=True, text=True)
if r.returncode:
    problems.append(r.stderr.strip() or r.stdout.strip())
elif r.stdout.strip():
    print("note:", r.stdout.strip())

# module conda environments must match the container environment of their label (copies drift otherwise)
ENV_OF_LABEL = {"demorigin_python": "containers/environment.yml",
                "demorigin_gadma": "containers/environment.gadma.yml",
                "demorigin_calling": "containers/environment.calling.yml",
                "demorigin_diyabc": "containers/environment.diyabc.yml"}
for d in sorted(glob.glob(os.path.join(ROOT, "modules/local/*"))):
    main_nf = os.path.join(d, "main.nf")
    if not os.path.exists(main_nf):
        continue
    src = open(main_nf).read()
    for label, env in ENV_OF_LABEL.items():
        if f"label '{label}'" in src:
            mine = os.path.join(d, "environment.yml")
            want = os.path.join(ROOT, env)
            if not os.path.exists(mine) or open(mine).read() != open(want).read():
                problems.append(f"{os.path.relpath(mine, ROOT)} differs from {env} (label {label})")

# scripts the modules call must be executable (Nextflow puts bin/ on PATH; a missing bit fails only at run time)
for f in sorted(glob.glob(os.path.join(ROOT, "bin", "*"))):
    if os.path.isfile(f) and open(f, "rb").read(2) == b"#!" and not os.access(f, os.X_OK):
        problems.append(f"bin/{os.path.basename(f)} is not executable (chmod +x)")

print("\n".join(problems) if problems else "all consistency checks passed")
sys.exit(1 if problems else 0)
