#!/usr/bin/env python3
"""Set up a demorigin run: check the software, ask about the data, write a ready-to-run folder.

  demorigin_setup.py                       interactive: checks, questions, then writes ./demorigin_run/
  demorigin_setup.py --check               only check Java, Nextflow, containers / conda, CPUs, memory, disk
  demorigin_setup.py --answers a.json -y   no questions: answers from a file (as saved by an earlier run)

The run folder holds:
  params.yaml         every pipeline parameter you chose (nextflow -params-file params.yaml)
  local.config        per-task CPU / memory / time ceilings (only when running on this machine, not SLURM)
  answers.json        your answers, for --answers next time
  samplesheet / popmap / coordinates, when made here from a metadata table (see make_samplesheet.py)
and the setup prints the nextflow command (and the SLURM head job) to start the run. The software comes as
prebuilt images (-profile singularity / apptainer / docker) or conda environments: nothing to build.

Only the Python standard library is needed (Python >= 3.8).
"""
import argparse
import json
import os
import platform
import re
import shlex
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PIPELINE = os.path.dirname(HERE)
CLARK_PARTITIONS = ("day-long-cpu", "week-long-cpu", "bio")   # Clark University's cluster has a profile (-profile clark)
sys.path.insert(0, HERE)
import make_samplesheet as ms  # noqa: E402

MIN_JAVA = 17
MIN_NEXTFLOW = (25, 10, 4)          # nextflow.config, manifest.nextflowVersion


def pipeline_version():
    try:
        txt = open(os.path.join(PIPELINE, "nextflow.config")).read()
        m = re.search(r"manifest\s*\{[^}]*?version\s*=\s*['\"]([^'\"]+)", txt, re.S)
        return m.group(1) if m else "dev"
    except OSError:
        return "dev"


VERSION = pipeline_version()


# ---------------------------------------------------------------- environment

def run(cmd, timeout=30):
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
        return p.returncode, (p.stdout or "") + (p.stderr or "")
    except (OSError, subprocess.TimeoutExpired) as e:
        return 127, str(e)


def total_memory_gb():
    try:
        with open("/proc/meminfo") as fh:
            for ln in fh:
                if ln.startswith("MemTotal:"):
                    return int(ln.split()[1]) / 1024 ** 2
    except OSError:
        pass
    if platform.system() == "Darwin":
        rc, out = run(["sysctl", "-n", "hw.memsize"])
        if rc == 0 and out.strip().isdigit():
            return int(out.strip()) / 1024 ** 3
    return None


def cpu_count():
    try:
        return len(os.sched_getaffinity(0))
    except AttributeError:
        return os.cpu_count() or 1


def check_environment(run_dir):
    """What is installed. Returns a dict and prints a table with hints."""
    env = {}
    rows = []

    def row(name, ok, detail, hint=""):
        rows.append((name, ok, detail, hint))

    v = sys.version_info
    row("python", v >= (3, 8), f"{v.major}.{v.minor}.{v.micro}", "Python 3.8 or newer")

    java = shutil.which("java")
    jv = None
    if java:
        rc, out = run([java, "-version"])
        m = re.search(r'version "(\d+)(?:\.(\d+))?', out)
        if m:
            jv = int(m.group(1)) if m.group(1) != "1" else int(m.group(2) or 0)
    env["java"] = jv
    row("java", bool(jv and jv >= MIN_JAVA), f"{jv or 'not found'}",
        f"Java {MIN_JAVA}+: `conda install -c conda-forge openjdk=17`, or SDKMAN (`sdk install java 17.0.10-tem`)")

    nf = shutil.which("nextflow")
    nfv = None
    if nf:
        rc, out = run([nf, "-version"], timeout=120)
        m = re.search(r"version\s+(\d+)\.(\d+)\.(\d+)", out)
        if m:
            nfv = tuple(int(x) for x in m.groups())
    env["nextflow"] = nf
    env["nextflow_version"] = nfv
    row("nextflow", bool(nfv and nfv >= MIN_NEXTFLOW), ".".join(map(str, nfv)) if nfv else ("found, version unknown"
                                                                                           if nf else "not found"),
        "`curl -s https://get.nextflow.io | bash` then move ./nextflow onto your PATH "
        f"(needs >= {'.'.join(map(str, MIN_NEXTFLOW))}; update with `nextflow self-update`)")

    engines = {}
    if shutil.which("docker"):
        rc, _ = run(["docker", "info"], timeout=20)
        engines["docker"] = rc == 0
        # Docker is optional: singularity/apptainer images are built without it, and conda needs no images
        row("docker (optional)", True, "running" if rc == 0 else
            "not usable here (fine: use singularity/apptainer or conda instead)")
    for e in ("singularity", "apptainer"):
        if shutil.which(e):
            engines[e] = True
            row(e, True, run([e, "--version"])[1].strip().splitlines()[0] if run([e, "--version"])[0] == 0 else "found")
    for e in ("mamba", "micromamba", "conda"):
        if shutil.which(e):
            engines[e] = True
            row(e, True, "found")
    if not engines:
        row("containers / conda", False, "none found",
            "install one of: conda/mamba (Miniforge), Docker, Singularity/Apptainer")
    env["engines"] = engines

    env["slurm"] = bool(shutil.which("sbatch"))
    env["partitions"] = []
    if env["slurm"]:
        row("slurm", True, "sbatch found")
        if shutil.which("sinfo"):
            rc, out = run(["sinfo", "-h", "-o", "%P"])[:2]
            if rc == 0:
                env["partitions"] = sorted({p.strip().rstrip("*") for p in out.split()})
                row("partitions", True, " ".join(env["partitions"]) or "none listed")

    env["cpus"] = cpu_count()
    env["memory_gb"] = total_memory_gb()
    row("cpus", env["cpus"] >= 2, str(env["cpus"]), "GADMA runs several fits in parallel; 8+ CPUs recommended")
    mem = env["memory_gb"]
    row("memory", bool(mem and mem >= 8), f"{mem:.1f} GB" if mem else "unknown",
        "8 GB is the minimum for the test data; real data with variant calling wants 32+ GB")
    d = run_dir if os.path.isdir(run_dir) else (os.path.dirname(os.path.abspath(run_dir)) or ".")
    try:
        free = shutil.disk_usage(d).free / 1024 ** 3
    except OSError:
        free = None
    env["disk_gb"] = free
    row("disk (run folder)", bool(free and free >= 20), f"{free:.0f} GB free" if free else "unknown",
        "the work folder grows large (BAMs, GVCFs, GADMA runs): allow 100+ GB for variant calling")

    print("\nsoftware and resources")
    for name, ok, detail, hint in rows:
        mark = "ok " if ok else "!! "
        print(f"  {mark} {name:<20} {detail}")
        if not ok and hint:
            print(f"       -> {hint}")
    env["ready"] = all(ok for name, ok, _, _ in rows if name in ("python", "java", "nextflow"))
    return env


# ---------------------------------------------------------------- questions

class Asker:
    """Interactive prompts with defaults; with --yes or an answers file nothing is asked."""

    def __init__(self, answers, assume_yes, base="."):
        self.base = base
        self.answers = dict(answers or {})
        self.given = dict(self.answers)
        self.yes = assume_yes
        self.interactive = sys.stdin.isatty() and not assume_yes

    def ask(self, key, prompt, default=None, choices=None, kind="str", required=False, check=None, help=None):
        if key in self.given:
            val = self.given[key]
            if kind == "path" and isinstance(val, str) and val:
                # relative paths in an answers file are taken relative to that file, not the working directory
                val = os.path.abspath(os.path.join(self.base, os.path.expanduser(val)))
            err = self._validate(val, choices, kind, check)
            if err:
                sys.exit(f"answers: {key} = {val!r}: {err}")
            self.answers[key] = val
            return val
        if not self.interactive:
            if required and default in (None, ""):
                sys.exit(f"no answer for '{key}' ({prompt}); add it to the answers file or run interactively")
            self.answers[key] = default
            return default
        if help:
            print(f"\n  {help}")
        while True:
            opts = f" [{'/'.join(choices)}]" if choices else ""
            dflt = f" ({default})" if default not in (None, "") else ""
            raw = input(f"? {prompt}{opts}{dflt}: ").strip()
            if raw == "" and default not in (None, ""):
                val = default
            elif raw == "" and not required:
                val = None
            elif raw == "":
                print("    an answer is needed")
                continue
            else:
                val = self._convert(raw, kind)
            err = self._validate(val, choices, kind, check)
            if err:
                print(f"    {err}")
                continue
            self.answers[key] = val
            return val

    @staticmethod
    def _convert(raw, kind):
        if kind == "bool":
            return raw.lower() in ("y", "yes", "true", "1")
        if kind == "float":
            try:
                return float(raw)
            except ValueError:
                return raw
        if kind == "int":
            try:
                return int(raw)
            except ValueError:
                return raw
        if kind == "path":
            return os.path.abspath(os.path.expanduser(raw))
        return raw

    @staticmethod
    def _validate(val, choices, kind, check):
        if val is None:
            return None
        if choices and val not in choices:
            return f"choose one of {', '.join(choices)}"
        if kind == "float" and not isinstance(val, (int, float)):
            return "a number is needed (e.g. 1e-8)"
        if kind == "int" and not isinstance(val, int):
            return "a whole number is needed"
        if kind == "path" and not os.path.exists(os.path.expanduser(str(val))):
            return f"not found: {val}"
        if check:
            return check(val)
        return None

    def yesno(self, key, prompt, default=True, help=None):
        v = self.ask(key, prompt + " (y/n)", "y" if default else "n", kind="str", help=help,
                     check=lambda x: None if str(x).lower() in ("y", "n", "yes", "no", "true", "false") else "y or n")
        return str(v).lower() in ("y", "yes", "true")


def range_check(v):
    if v in (None, ""):
        return None
    parts = str(v).split(",")
    try:
        lo, hi = (float(x) for x in parts)
    except ValueError:
        return "give two numbers: lo,hi"
    return None if 0 < lo < hi else "need 0 < lo < hi"


def positive(v):
    return None if v is None or (isinstance(v, (int, float)) and v > 0) else "must be > 0"


def memory_check(v):
    return None if re.fullmatch(r"\d+(\.\d+)?\s*\.?\s*(GB|MB|TB)", str(v), re.I) else "like 64.GB"


def time_check(v):
    return None if re.fullmatch(r"\d+(\.\d+)?\s*\.?\s*(h|d|m)", str(v), re.I) else "like 72.h or 3.d"


# ---------------------------------------------------------------- inputs

def read_popmap(path):
    out = {}
    with open(path) as fh:
        for ln in fh:
            f = ln.split()
            if len(f) >= 2 and not ln.startswith("#"):
                out[f[0]] = f[1]
    return out


def read_coords_pops(path):
    header, rows = ms.sniff_reader(path)
    if "population" not in header:
        return None
    return {r["population"] for r in rows}


def make_from_metadata(ask, route, run_dir, P, A):
    """Build the samplesheet or popmap (and coordinates) from a metadata table with make_samplesheet.py."""
    meta = ask.ask("metadata", "metadata table (CSV/TSV with sample, population, year, latitude, longitude)",
                   kind="path", required=True,
                   help="One row per specimen. Column names are recognised loosely (sample/specimen/voucher, "
                        "population/pop/region, year/collection_date, lat/latitude, lon/longitude, ploidy).")
    argv_common = ["--metadata", meta]
    for k, flag in (("sample_col", "--sample-col"), ("pop_col", "--pop-col")):
        v = ask.answers.get(k)
        if v:
            argv_common += [flag, v]
    if A.get("outgroup_pop"):
        argv_common += ["--outgroup-pop", A["outgroup_pop"]]
    coords = os.path.join(run_dir, "pop_coords.csv")
    if route == "reads":
        reads = ask.ask("reads_dir", "folder with the sequencing files (FASTQ/BAM/CRAM/GVCF; searched recursively)",
                        kind="path", required=True)
        out = os.path.join(run_dir, "samplesheet.tsv")
        argv = ["reads", "--reads", reads, "--out", out, "--pop-coords", coords,
                "--sample-coords", os.path.join(run_dir, "sample_coords.csv")] + argv_common
        lib = ask.ask("library_regex", "regular expression for library names in file names (blank: one library "
                                       "per sample)", default="")
        if lib:
            argv += ["--library-regex", lib]
    else:
        out = os.path.join(run_dir, "popmap.txt")
        argv = ["vcf", "--vcf", P["vcf"], "--popmap", out, "--sample-years", os.path.join(run_dir, "sample_years.csv"),
                "--sample-ploidy", os.path.join(run_dir, "sample_ploidy.csv"),
                "--pop-coords", coords, "--sample-coords", os.path.join(run_dir, "sample_coords.csv")] + argv_common
    print(f"\n$ make_samplesheet.py {' '.join(shlex.quote(x) for x in argv)}")
    try:
        ms.main(argv)
    except SystemExit as e:
        if e.code not in (0, None):
            sys.exit(f"\nmake_samplesheet.py stopped ({e.code}); fix the metadata or the files and run setup again")
    made = {"table": out}
    if os.path.exists(coords):
        made["pop_coords"] = coords
    if route == "vcf" and os.path.exists(os.path.join(run_dir, "sample_years.csv")):
        made["sample_years"] = os.path.join(run_dir, "sample_years.csv")
    if route == "vcf" and os.path.exists(os.path.join(run_dir, "sample_ploidy.csv")):
        made["sample_ploidy"] = os.path.join(run_dir, "sample_ploidy.csv")
    return made


def populations_of(P):
    if P.get("input"):
        _, rows = ms.sniff_reader(P["input"])
        return {r["population"] for r in rows}
    if P.get("popmap"):
        return set(read_popmap(P["popmap"]).values())
    return set()


def selected_populations(P, pops):
    """The populations the run analyses: --populations (a comma list here) or all; the outgroup is always kept."""
    sel = P.get("populations")
    if not sel:
        return set(pops)
    return {x.strip() for x in str(sel).split(",") if x.strip()} | ({P["outgroup_pop"]} if P.get("outgroup_pop") else set())


def validate(P, problems):
    allpops = populations_of(P)
    og = P.get("outgroup_pop")
    pops = selected_populations(P, allpops)
    unknown = sorted(pops - allpops)
    if unknown and allpops:
        problems.error(f"--populations: unknown population(s) {', '.join(unknown)} "
                       f"(present: {', '.join(sorted(allpops))})")
    pops &= allpops or pops
    if len(pops - {og}) < 2 and allpops:
        problems.error("fewer than 2 ingroup populations selected")
    if og and og not in pops:
        problems.error(f"outgroup population '{og}' is not among the populations ({', '.join(sorted(allpops))})")
    ingroup = pops - {og}
    if P.get("pop_coords"):
        cp = read_coords_pops(P["pop_coords"])
        if cp is None:
            problems.error(f"{P['pop_coords']}: needs a header with population,latitude,longitude")
        else:
            miss = sorted(ingroup - cp)
            if miss:
                problems.error(f"{P['pop_coords']} has no coordinates for: {', '.join(miss)}")
    if P.get("pop_sets") and P["pop_sets"] != "auto":
        for s in P["pop_sets"].split(";"):
            names = [x.strip() for x in s.split(",") if x.strip()]
            bad = [x for x in names if x not in pops]
            if bad:
                problems.error(f"--pop_sets '{s}': unknown population(s) {', '.join(bad)}")
            if not 2 <= len(names) <= 3:
                problems.error(f"--pop_sets '{s}': GADMA sets have 2 or 3 populations")
    if P.get("input"):
        _, rows = ms.sniff_reader(P["input"])
        ms.check_rows(rows, problems, base=os.path.dirname(os.path.abspath(P["input"])), outgroup=og)
    if P.get("vcf") and P.get("popmap"):
        vs = set(ms.vcf_samples(P["vcf"]))
        pm = read_popmap(P["popmap"])
        n_in = len(vs & set(pm))
        if n_in == 0:
            problems.error("no sample of the popmap is in the VCF (different sample names?)")
        elif n_in < len(pm):
            problems.warn(f"{len(pm) - n_in} popmap samples are not in the VCF")
    if not P.get("mutation_rate"):
        problems.warn("no mutation rate: split times stay relative, without dates")
    elif P.get("vcf") and not P.get("callable_length"):
        problems.warn("no --callable_length on the VCF route: split times stay in relative units")
    elif not (P.get("generation_time") or P.get("generation_time_range")):
        problems.warn("no generation time: split times come out in generations, not calendar years")
    return pops


# ---------------------------------------------------------------- writing

def yaml_value(v):
    """A scalar for params.yaml: numbers and true/false as they are, text quoted (JSON strings are YAML)."""
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, (int, float)):
        return repr(v)
    return json.dumps(str(v))


def write_params(path, P):
    lines = [f"# demorigin {VERSION}: written by demorigin_setup.py. Use with -params-file; edit freely.", ""]
    lines += [f"{k}: {yaml_value(v)}" for k, v in P.items() if v not in (None, "")]
    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")


def write_local_config(path, A):
    with open(path, "w") as fh:
        fh.write(f"// demorigin {VERSION}: the most any one task may use on this machine (use with -c)\n"
                 f"process {{\n    resourceLimits = [ cpus: {int(A['max_cpus'])}, memory: {groovy_unit(A['max_memory'])}, "
                 f"time: {groovy_unit(A.get('max_time') or '72.h')} ]\n}}\n")


def profiles_of(A):
    """-profile: the software (images or conda) plus, on SLURM, the scheduler settings."""
    prof = [A["profile"]]
    if A["executor"] == "slurm":
        prof.append({"tiered": "slurm_tiered", "clark": "clark"}.get(A.get("slurm_scheme"), "slurm"))
    return ",".join(prof)


def commands(run_dir, P, A):
    """The command that starts (and, re-run, resumes) the run, and its SLURM head job."""
    pf = os.path.join(run_dir, "params.yaml")
    cfg = f" -c {shlex.quote(os.path.join(run_dir, 'local.config'))}" if A["executor"] != "slurm" else ""
    # images / environments are kept in one cache folder, shared by every run (downloaded or built once)
    cache_var = {"singularity": "NXF_SINGULARITY_CACHEDIR", "apptainer": "NXF_APPTAINER_CACHEDIR",
                 "conda": "NXF_CONDA_CACHEDIR", "mamba": "NXF_CONDA_CACHEDIR"}.get(A["profile"])
    cache = ""
    if cache_var:
        A["cache_dir"] = A.get("cache_dir") or os.path.join(os.path.expanduser("~"), ".cache", "demorigin", A["profile"])
        cache = f"{cache_var}={shlex.quote(A['cache_dir'])} "
    cmd = (f"{cache}nextflow run {shlex.quote(PIPELINE)} -profile {profiles_of(A)} -params-file {shlex.quote(pf)}{cfg} "
           f"-w {shlex.quote(A['work_dir'])} -resume")
    head = None
    if A["executor"] == "slurm":
        tiered = A.get("slurm_scheme") in ("tiered", "clark")
        # Nextflow itself needs little (1-2 CPUs, 8 GB) but must outlive every task it submits
        queue = str(P.get("slurm_queues") or "").split(",")[2].strip() if tiered and P.get("slurm_queues") \
            else (P.get("slurm_queue") or "")
        opts = " ".join(filter(None, [f"-p {queue}" if queue else "", f"-t {A.get('head_job_time', '7-00:00:00')}",
                                      "-c 2 --mem 8G -J demorigin -o demorigin_head_%j.log",
                                      P.get("slurm_options") or ""]))
        head = f"cd {shlex.quote(run_dir)} && sbatch {opts} --wrap {shlex.quote(cmd)}"
    return cmd, head


def write_outputs(run_dir, P, A):
    os.makedirs(run_dir, exist_ok=True)
    pf = os.path.join(run_dir, "params.yaml")
    write_params(pf, P)
    if A["executor"] != "slurm":
        write_local_config(os.path.join(run_dir, "local.config"), A)
    with open(os.path.join(run_dir, "answers.json"), "w") as fh:
        json.dump(A, fh, indent=2, default=str)
    return pf


def groovy_unit(v):
    """'64.GB', '64 GB', '64GB', '3.d' -> the Nextflow literal 64.GB / 3.d for a config file."""
    m = re.fullmatch(r"\s*(\d+(?:\.\d+)?)\s*\.?\s*([A-Za-z]+)\s*", str(v))
    if not m:
        raise ValueError(f"not a size or duration: {v!r}")
    num, unit = m.groups()
    unit = unit.upper() if unit.lower() in ("gb", "mb", "tb", "kb") else unit.lower()
    smaller = {"TB": ("GB", 1024), "GB": ("MB", 1024), "MB": ("KB", 1024), "d": ("h", 24), "h": ("m", 60)}
    while float(num) != int(float(num)) and unit in smaller:      # 1.5.TB is no literal: 1536.GB
        unit, f = smaller[unit]
        num = str(float(num) * f)
    return f"{int(float(num))}.{unit}"


# ---------------------------------------------------------------- main flow

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run-dir", default="demorigin_run", help="folder to write (default ./demorigin_run)")
    ap.add_argument("--answers", help="JSON answers (as written to answers.json by an earlier run)")
    ap.add_argument("-y", "--yes", action="store_true", help="no questions: use the answers file and defaults")
    ap.add_argument("--check", action="store_true", help="only check the software and resources")
    ap.add_argument("--run-test", action="store_true", help="run the bundled test data with these settings at the end")
    a = ap.parse_args()

    run_dir = os.path.abspath(a.run_dir)
    print(f"demorigin {VERSION} setup  (pipeline: {PIPELINE})")
    env = check_environment(run_dir)
    if a.check:
        sys.exit(0 if env["ready"] else 1)
    if not env["ready"]:
        print("\nJava and Nextflow are needed to run the pipeline; setup continues so the run folder is ready "
              "once they are installed.")

    answers = json.load(open(a.answers)) if a.answers else {}
    ask = Asker(answers, a.yes, base=os.path.dirname(os.path.abspath(a.answers)) if a.answers else ".")
    P = {}   # pipeline parameters
    A = ask.answers

    print("\n--- data")
    route = ask.ask("route", "start from a population VCF, or from reads/BAMs (variant calling)?", "vcf",
                    choices=["vcf", "reads"])
    make = False
    if route == "vcf":
        P["vcf"] = ask.ask("vcf", "population VCF (.vcf.gz)", kind="path", required=True)
        make = ask.yesno("make_tables", "make the popmap and coordinates from a metadata table?", default=True,
                         help="Answer n if you already have a popmap (sample<TAB>population) and a coordinates CSV.")
    else:
        P["reference"] = ask.ask("reference", "reference FASTA the reads are mapped to", kind="path", required=True)
        make = ask.yesno("make_tables", "make the samplesheet and coordinates from a metadata table + a reads folder?",
                         default=True, help="Answer n if you already have a samplesheet.")
    og = ask.ask("outgroup_pop", "population name of the outgroup samples in your data (blank: none)", default="",
                 help="Outgroup samples (a sister species or a distant lineage) polarise the alleles for ψ and the unfolded "
                      "spectrum. Give them their own population, e.g. OUTGROUP.")
    if og:
        P["outgroup_pop"] = og
    if make:
        made = make_from_metadata(ask, route, run_dir, P, A)
        if route == "reads":
            P["input"] = made["table"]
        else:
            P["popmap"] = made["table"]
            if made.get("sample_years"):
                P["sample_years"] = made["sample_years"]
            if made.get("sample_ploidy"):
                P["sample_ploidy"] = made["sample_ploidy"]
        if made.get("pop_coords"):
            P["pop_coords"] = made["pop_coords"]
    else:
        if route == "reads":
            P["input"] = ask.ask("input", "samplesheet (CSV/TSV)", kind="path", required=True)
        else:
            P["popmap"] = ask.ask("popmap", "popmap (sample<TAB>population)", kind="path", required=True)
            sy = ask.ask("sample_years", "sample,year table for the museum-specimen analyses (blank: none)",
                         kind="path")
            if sy:
                P["sample_years"] = sy
    if not P.get("pop_coords"):
        pc = ask.ask("pop_coords", "population coordinates CSV (population,latitude,longitude; blank: none, which skips the "
                                   "search for the geographic origin)", kind="path")
        if pc:
            P["pop_coords"] = pc
        else:
            P["skip_origin"] = True
    if make and os.path.exists(os.path.join(run_dir, "sample_coords.csv")):
        if ask.yesno("use_sample_coords", "use the specimens' own coordinates for per-specimen ψ?", default=False):
            P["sample_coords"] = os.path.join(run_dir, "sample_coords.csv")

    if not og:
        og_g = ask.ask("outgroup_genomes", "outgroup genomes CSV (name,type,file_1,file_2; blank: none)", kind="path")
        if og_g:
            P["outgroup_genomes"] = og_g
            if not P.get("reference"):
                P["reference"] = ask.ask("reference", "reference FASTA the VCF was called against", kind="path",
                                         required=True)
    if not (P.get("outgroup_pop") or P.get("outgroup_genomes")):
        print("  no outgroup: spectra will be folded and ψ needs INFO/AA in the VCF (or it is skipped)")

    P["ploidy"] = ask.ask("ploidy", "ploidy of the genotypes", "auto", choices=["auto", "haploid", "diploid"],
                          help="auto decides from the calls. Haploid organisms, also if they were called as diploid, are "
                               "'haploid'; tissue with two genomes per cell (dikaryotic fungi) is 'diploid'. For a few "
                               "haploid samples among diploid ones, keep auto/diploid and mark them in "
                               "a ploidy column of the metadata (or --sample_ploidy).")

    allpops = populations_of(P)
    print(f"\n--- populations  (in your data: {', '.join(sorted(allpops)) or '?'})")
    sel = ask.ask("populations", "populations to analyse, comma-separated (blank: all; the outgroup is always kept)",
                  "", check=lambda v: None if not v or not allpops or set(x.strip() for x in str(v).split(",")
                                                                           if x.strip()) <= allpops
                  else "unknown population(s): " + ", ".join(sorted(set(x.strip() for x in str(v).split(","))
                                                                     - allpops)))
    if sel:
        P["populations"] = ",".join(x.strip() for x in str(sel).split(",") if x.strip())
    ex_s = ask.ask("exclude_samples", "samples to leave out, comma-separated or a file of names (blank: none)", "")
    if ex_s:
        P["exclude_samples"] = ex_s
    pops = selected_populations(P, allpops) & (allpops or selected_populations(P, allpops))
    print(f"\n--- models  (populations: {', '.join(sorted(pops)) or '?'})")
    ingroup = sorted(pops - {og})
    dem = ask.ask("demography", "demographic method", "gadma", choices=["gadma", "diyabc", "gadma,diyabc", "none"],
                  help="gadma: tree, sizes, split times and migration (days). diyabc: in which order two or three regions "
                       "branched off, and after how many arrivals (hours, no dates). Both can run side by side.")
    if dem != "gadma":
        P["demography"] = dem
    if "diyabc" in dem:
        def known(v, n=(1,)):
            x = [y.strip() for y in str(v).split(",") if y.strip()]
            bad = [y for y in x if y not in ingroup] if ingroup else []
            return (f"unknown population(s): {', '.join(bad)}" if bad else None if len(set(x)) in n
                    else f"name {' or '.join(map(str, n))}")
        P["diyabc_source"] = ask.ask("diyabc_source", "population nearest to where the others came from", required=True, check=known)
        P["diyabc_regions"] = ask.ask("diyabc_regions", "the two or three regions whose spread you want to know about, "
                                      "comma-separated", required=True, check=lambda v: known(v, (2, 3)))
        P["diyabc_second_arrival"] = ask.ask("diyabc_second_arrival", "one of them that may have been colonised twice (blank: none)", "",
                                             check=lambda v: None if not v or v in str(P["diyabc_regions"]).replace(" ", "").split(",")
                                             else "not one of the regions")
        if ask.yesno("diyabc_test_origin", "also test whether the origin lies near the source, near the regions or elsewhere?", default=False):
            P["diyabc_test_origin"] = True
    default_sets = "auto" if len(ingroup) > 3 and "gadma" in dem else ""
    ps = ask.ask("pop_sets", "population sets for GADMA ('A,B,C;A,D,E'; 'auto' = trios covering every pair; "
                             "blank = all, if <= 3)", default_sets) if "gadma" in dem else None
    if ps:
        P["pop_sets"] = ps

    print("\n--- dating (needs a mutation rate; on the VCF route also the callable length; for years also a generation time)")
    mu = ask.ask("mutation_rate", "mutation rate of your organism, per site per generation (blank: split times stay relative)",
                 kind="float", check=positive,
                 help="There is no default: rates differ a hundredfold between organisms. docs/usage.md, 'Which mutation rate?', "
                      "lists published ones.")
    if mu:
        P["mutation_rate"] = mu
    if route == "vcf":
        cl = ask.ask("callable_length", "callable genome length in bp, including invariant sites "
                                        "(blank: relative units)", kind="int", check=positive,
                     help="From the VCF route the pipeline cannot count invariant sites; the reads route "
                          "counts them from the GVCFs.")
        if cl:
            P["callable_length"] = cl
    if mu:
        mr = ask.ask("mutation_rate_range", "mutation rate range 'lo,hi' to widen the date intervals (blank: none)",
                     check=range_check)
        if mr:
            P["mutation_rate_range"] = mr
    g = ask.ask("generation_time", "years per generation (blank: give a range instead)", kind="float",
                check=positive)
    if g:
        P["generation_time"] = g
    gr = ask.ask("generation_time_range", "generation time range 'lo,hi' in years (blank: none)",
                 check=range_check)
    if gr:
        P["generation_time_range"] = gr
    sy = ask.ask("sampling_year", "calendar year dates count back from (blank: the latest collection / this year)",
                 kind="int")
    if sy:
        P["sampling_year"] = sy
    ty = ask.ask("dating_threshold_year", "a year to compare the split dates with, e.g. a known "
                 "introduction date (blank: none)", kind="int",
                 help="The report then gives, for each split, the probability that it is after this year.")
    if ty:
        P["dating_threshold_year"] = ty

    print("\n--- software")
    eng = env["engines"]
    avail = [p for p, ok in (("singularity", eng.get("singularity")), ("apptainer", eng.get("apptainer")),
                             ("mamba", eng.get("mamba") or eng.get("micromamba")), ("conda", eng.get("conda")),
                             ("docker", eng.get("docker")), ("wave", eng.get("docker"))) if ok]
    choices = ["mamba", "conda", "docker", "singularity", "apptainer", "wave"]
    prof = ask.ask("profile", "how to provide the software", avail[0] if avail else "conda", choices=choices,
                   help="singularity/apptainer: prebuilt images, pulled on first use (no Docker needed; the usual "
                        "choice on a cluster). mamba/conda: environments built from the module recipes. docker: the "
                        "same prebuilt images. wave: images built on the fly (needs Docker and internet). "
                        f"Found here: {', '.join(avail) or 'none'}.")
    # singularity and apptainer are interchangeable for the images: use the one this machine has
    other = {"singularity": "apptainer", "apptainer": "singularity"}.get(prof)
    if other and prof not in avail and other in avail:
        print(f"  note: {prof} not found, {other} is: using -profile {other}")
        prof = ask.answers["profile"] = other
    A["profile"] = prof
    if prof not in avail:
        print(f"  note: {prof} was not found on this machine; install it before running")

    print("\n--- compute")
    ex = ask.ask("executor", "where tasks run", "slurm" if env["slurm"] else "local", choices=["local", "slurm"])
    scheme = "single"
    if ex == "slurm":
        parts = env.get("partitions", [])
        tiers = all(t in parts for t in CLARK_PARTITIONS)
        if ask.given.get("slurm_scheme") == "clark":     # Clark's cluster, also when setup runs elsewhere
            ask.given["slurm_scheme"], tiers = "tiered", True
        scheme = ask.ask("slurm_scheme", "partitions: one for every job, or tiered (short / long / unlimited "
                         "partitions by job length, moving up a tier on retry)",
                         "tiered" if tiers else "single", choices=["single", "tiered"],
                         help=(f"Partitions here: {', '.join(parts)}. " if parts else "")
                         + "Tiered needs three partitions: a short one for most jobs, a long one for the GADMA "
                           "fits, and one with no (or a very long) time limit for the head job and last retries.")
        A["slurm_scheme"] = scheme
        if scheme == "tiered":
            def three(v, kind):
                xs = [x.strip() for x in str(v).split(",")]
                if len(xs) != 3 or not all(xs):
                    return "three values, comma-separated"
                if kind == "int" and not all(x.isdigit() and int(x) > 0 for x in xs):
                    return "three whole numbers of hours"
                return None
            P["slurm_queues"] = A["slurm_queues"] = ask.ask("slurm_queues", "partitions short,long,unlimited",
                                        ",".join(CLARK_PARTITIONS) if tiers else None, required=True, check=lambda v: three(v, "str"))
            P["slurm_hours"] = A["slurm_hours"] = ask.ask("slurm_hours", "hours each may run, just under its limit (short,long,"
                                       "unlimited; 1440 = 60 days)", "23,143,1440",
                                       check=lambda v: three(v, "int"))
            missing = [q for q in str(A["slurm_queues"]).split(",") if parts and q.strip() not in parts]
            if missing:
                print(f"  note: not among this cluster's partitions: {', '.join(missing)}")
        if scheme == "single":
            P["slurm_queue"] = A["slurm_queue"] = ask.ask("slurm_queue", "SLURM partition (blank: the default)", "")
        P["slurm_options"] = A["slurm_options"] = ask.ask("slurm_options", "extra sbatch options, e.g. --account=mylab (blank: none)", "")
        P["slurm_queue_size"] = A["slurm_queue_size"] = ask.ask("slurm_queue_size", "max jobs queued at once",
                                        100 if scheme == "tiered" else 50, kind="int", check=positive)
        if scheme == "tiered" and str(P.get("slurm_queues")) == ",".join(CLARK_PARTITIONS):
            A["slurm_scheme"] = "clark"     # -profile clark: the same tiered settings
        A["head_job_time"] = ask.ask("head_job_time", "time limit of the Nextflow head job",
                                     "90-00:00:00" if scheme == "tiered" else "7-00:00:00")
        cpus_d, mem_d, time_d = 16, "64.GB", "72.h"
    else:
        cpus_d = env["cpus"]
        mem = env.get("memory_gb") or 8
        mem_d = f"{max(2, int(mem * 0.9 - 1))}.GB"
        time_d = "72.h"
    if ex == "slurm":
        # the SLURM profiles set each job's resources and the per-task ceilings (resourceLimits)
        print("  resources: set per job by the SLURM profile (conf/slurm_tiered.config / base.config); to change "
              "them, add a -c config with process.resourceLimits")
    else:
        # per-task ceilings: written to local.config as process.resourceLimits (not params)
        A["max_cpus"] = ask.ask("max_cpus", "most CPUs one task may use", cpus_d, kind="int", check=positive)
        A["max_memory"] = ask.ask("max_memory", "most memory one task may use", mem_d, check=memory_check)
        A["max_time"] = ask.ask("max_time", "longest one task may run", time_d, check=time_check)
    P["outdir"] = ask.ask("outdir", "results folder", os.path.join(run_dir, "results"), kind="str")
    P["outdir"] = os.path.abspath(os.path.expanduser(P["outdir"]))
    A["work_dir"] = os.path.abspath(os.path.expanduser(
        ask.ask("work_dir", "work folder (large; scratch space is ideal)", os.path.join(run_dir, "work"))))
    A["executor"] = ex

    print("\n--- checking the inputs")
    prob = ms.Problems()
    validate(P, prob)
    ok = prob.report()
    if ok:
        print("  inputs look consistent")
    cmd, head = commands(run_dir, P, A)
    pf = write_outputs(run_dir, P, A)
    print(f"\nwrote {run_dir}/")
    for f in sorted(os.listdir(run_dir)):
        if os.path.isfile(os.path.join(run_dir, f)):
            print(f"  {f}")
    print("\nnext:")
    step = 1
    if not env["ready"]:
        print(f"  {step}. install Java {MIN_JAVA}+ and Nextflow (see the hints above)")
        step += 1
    test_cmd = (f"nextflow run {shlex.quote(PIPELINE)} -profile test,{A['profile']} "
                f"--outdir {shlex.quote(os.path.join(run_dir, 'test_results'))}")
    print(f"  {step}. optional, a short run on the bundled test data (30-60 min on 4 CPUs):\n       {test_cmd}")
    print(f"  {step + 1}. start the run (run the same command again to resume after a failure or a change):")
    print(f"       {head if head else cmd}")
    if head:
        print("     (that submits Nextflow itself as a long SLURM job; it submits every task as its own job)")
    print(f"\nChange any option in {pf} (all options: nextflow run {PIPELINE} --help --help_full, or docs/usage.md); "
          "-resume reuses finished steps.\nA first pilot: copy params.yaml to pilot.yaml, add 'pilot: true' and a pilot outdir, and run the "
          "command with -params-file pilot.yaml (options in a params file keep their type; on Nextflow 26.04 "
          "--pilot on the command line arrives as text and the pipeline stops).")
    if not ok:
        print("\nthere were errors in the inputs (above): fix them before running")
    if a.run_test:
        rc = subprocess.call(test_cmd, shell=True, cwd=run_dir)
        sys.exit(rc)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
