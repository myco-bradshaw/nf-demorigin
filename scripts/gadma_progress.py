#!/usr/bin/env python3
"""gadma_progress.py — how far running GADMA fits have got, read from their work folders.

  gadma_progress.py                       every GADMA job of yours in the SLURM queue (squeue, scontrol)
  gadma_progress.py 2803770 2803771       these SLURM job IDs
  gadma_progress.py work/d0/79676a...     these task work folders (any executor)

For each fit it prints how long GADMA has run, the repeat batch it is on, and per repeat the model stages
started, the likelihood evaluations made and the best log-likelihood so far. Then whether enough repeats
agree: within max(1, 0.1% of |logL|) of the best, as the pipeline judges them (--min-agree, default 3,
as --min_repeats_agree). Read-only: it touches nothing in the run.
"""
import argparse
import glob
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.realpath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "bin"))
from gadma_batches import HEADINGS, read_log, row_ll, table_lines  # noqa: E402
from summarize_gadma import REPEAT_TOL  # noqa: E402

FITNESS = re.compile(r"Value of fitness:\s*(-?[\d.]+(?:[eE][-+]?\d+)?)")
CLOCK = re.compile(r"^\[(\d+):(\d\d):(\d\d)\]\s*$", re.M)


def run(cmd):
    try:
        return subprocess.run(cmd, capture_output=True, text=True, check=False).stdout
    except FileNotFoundError:
        return ""


def gadma_jobs():
    """(job id, job name) of the user's queued SLURM jobs whose name says GADMA (not its CIs or refits)."""
    out = run(["squeue", "-h", "-u", os.environ.get("USER", ""), "-o", "%i|%j|%T"])
    jobs = []
    for line in out.splitlines():
        jid, name, state = (line.split("|") + ["", "", ""])[:3]
        if "GADMA" in name.upper() and not re.search(r"GADMA_(CI|SUMMARIZE)", name.upper()):
            jobs.append((jid.strip(), name.strip(), state.strip()))
    return jobs


def job_workdir(jid):
    m = re.search(r"WorkDir=(\S+)", run(["scontrol", "show", "job", str(jid)]))
    return m.group(1) if m else None


def last_fitness(path):
    best = None
    try:
        with open(path, errors="replace") as fh:
            for line in fh:
                m = FITNESS.search(line)
                if m:
                    best = float(m.group(1))
    except OSError:
        pass
    return best


def count_lines(path):
    try:
        with open(path, "rb") as fh:
            return sum(1 for _ in fh)
    except OSError:
        return None


def repeats(gdir):
    out = []
    for r in sorted((x for x in os.listdir(gdir) if x.isdigit()), key=int):
        rd = os.path.join(gdir, r)
        if not os.path.isdir(rd):
            continue
        out.append({"repeat": int(r),
                    "stages": sum(1 for f in os.listdir(rd) if "save" in f),
                    "evaluations": count_lines(os.path.join(rd, "eval_file")),
                    "best": last_fitness(os.path.join(rd, "GADMA_GA.log"))})
    return out


def agreement(lls, min_agree):
    lls = sorted((v for v in lls if v is not None), reverse=True)
    if not lls:
        return 0, 0, None
    tol = max(1.0, REPEAT_TOL * abs(lls[0]))
    return sum(1 for v in lls if lls[0] - v <= tol), len(lls), tol


def hours(txt):
    m = list(CLOCK.finditer(txt))
    if not m:
        return None
    h, mi, s = (int(x) for x in m[-1].groups())
    return h + mi / 60 + s / 3600


CKPT = re.compile(r'gadma_checkpointed\.sh\s+\S+\s+(\S+)\s+"([^"]*)"')


def checkpoint_info(workdir):
    """{batch output folder: (hours saved in its checkpoint over all attempts, resumes)} from .command.sh."""
    info = {}
    try:
        txt = open(os.path.join(workdir, ".command.sh"), errors="replace").read()
    except OSError:
        return info
    for out, ck in CKPT.findall(txt):
        if not ck or "$" in ck:
            continue
        try:
            secs = float(open(os.path.join(ck, "runtime_seconds")).read().strip())
        except (OSError, ValueError):
            continue
        try:
            nres = int(open(os.path.join(ck, "n_resumes")).read().strip())
        except (OSError, ValueError):
            nres = 0
        info[out] = (secs / 3600, nres)
    # later batches checkpoint next to the first batch's checkpoint, as <checkpoint>__batch<n>
    first = next(iter(CKPT.findall(txt)), (None, ""))[1]
    if first and "$" not in first:
        for b in glob.glob(first + "__batch[0-9]*"):
            n = re.sub(r".*__batch", "", b)
            try:
                secs = float(open(os.path.join(b, "runtime_seconds")).read().strip())
                nres = int(open(os.path.join(b, "n_resumes")).read().strip() or 0)
            except (OSError, ValueError):
                continue
            info[f"_b{n}"] = (secs / 3600, nres)
    return info


def report(workdir, min_agree, label=None):
    mains = sorted(d for d in glob.glob(os.path.join(workdir, "*_gadma")) if os.path.isdir(d))
    if not mains:
        print(f"{label or workdir}: no GADMA output folder (*_gadma) in {workdir}")
        return
    for main in mains:
        fit = os.path.basename(main)[:-len("_gadma")]
        batches = sorted(glob.glob(main + "_b[0-9]*"), key=lambda d: int(re.sub(r".*_b", "", d)))
        current = batches[-1] if batches else main
        print(f"== {fit}" + (f"  ({label})" if label else ""))
        print(f"   work folder: {workdir}")
        t = hours(read_log(current))
        merged = len(repeats(main))
        ck = checkpoint_info(workdir)
        key = os.path.basename(main) if not batches else "_b" + re.sub(r".*_b", "", current)
        saved = ck.get(key)
        if saved is None and not batches:
            saved = next((v for k, v in ck.items() if not k.startswith("_b")), None)
        print(f"   batch {len(batches) + 1}" + (f" (earlier batches merged: {merged} repeats)" if batches else "")
              + (f", GADMA clock {t:.1f} h since this attempt started" if t is not None else ""))
        if saved and saved[1] > 0:
            print(f"   resumed {saved[1]} time(s) from its checkpoint: {saved[0]:.1f} h on this batch in all, "
                  "as of the last save (the counts below restart at each resume)")
        reps = repeats(current)
        for r in reps:
            ev = "?" if r["evaluations"] is None else f"{r['evaluations']:,}"
            best = "none yet" if r["best"] is None else f"{r['best']:.2f}"
            print(f"   repeat {r['repeat']:>3}: stage {r['stages']}  {ev:>9} evaluations  best logL {best}")
        # agreement over every repeat so far: GADMA's own table (merged batches) plus the running batch's repeats
        _, rows = table_lines(read_log(main), HEADINGS[0])
        lls = [row_ll(x) for x in rows] if batches else []
        lls += [r["best"] for r in reps]
        k, n, tol = agreement(lls, min_agree)
        if n:
            top = sorted((v for v in lls if v is not None), reverse=True)
            gap = f", next best {top[0] - top[1]:.1f} below" if len(top) > 1 else ""
            verdict = "enough" if k >= min_agree else f"need {min_agree}"
            print(f"   agreement: {k} of {n} repeats within {tol:.1f} of the best ({top[0]:.2f}{gap}) — {verdict}")
        if len(batches) == 0 and reps and k < min_agree:
            print("   if this batch ends without agreement, another batch starts (up to --gadma_max_repeats)")
        print()


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    ap.add_argument("targets", nargs="*", help="SLURM job IDs or task work folders (default: your GADMA jobs)")
    ap.add_argument("--min-agree", type=int, default=3, help="repeats that must agree (--min_repeats_agree; 3)")
    a = ap.parse_args()
    if not a.targets:
        jobs = gadma_jobs()
        if not jobs:
            print("No GADMA jobs of yours in the SLURM queue. Give a job ID or a task work folder.")
            return 1
        for jid, name, state in jobs:
            wd = job_workdir(jid)
            if state != "RUNNING" or not wd:
                print(f"job {jid} ({name}): {state.lower() or 'not found'}\n")
                continue
            report(wd, a.min_agree, label=f"job {jid}")
        return 0
    for t in a.targets:
        if os.path.isdir(t):
            report(os.path.abspath(t), a.min_agree)
        else:
            wd = job_workdir(t)
            if wd:
                report(wd, a.min_agree, label=f"job {t}")
            else:
                print(f"{t}: neither a folder nor a SLURM job that scontrol knows\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
