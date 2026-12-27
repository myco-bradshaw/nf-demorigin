#!/usr/bin/env python3
"""gadma_batches.py — run more GADMA repeats when the first ones disagree.

A fit is interpreted only once several independent GADMA repeats reach the same best log-likelihood
(make_report.py: --min_repeats_agree). The GADMA module first runs --gadma_repeats repeats; while fewer
than --min_repeats_agree of them reach the best, it runs another batch of the same size (a new GADMA run
with the same settings and fresh random starts) and merges it into the first, up to --gadma_max_repeats.

  agree DIR --min-agree K           print "<repeats at the best> <repeats> <needed>" for a GADMA output dir
  merge MAIN BATCH                  move BATCH's repeats into MAIN as the next repeat numbers, add its rows to
                                    MAIN's result tables, and take its best-model files when they are better

After a merge MAIN looks like one GADMA run with all the repeats: numbered repeat folders, a GADMA.log whose
last 'All best by ...' tables list every repeat (summarize_gadma.py reads the last table), and best-model
files of the best repeat overall, for each criterion (log-likelihood, CLAIC or AIC). Each batch keeps its own
log as GADMA_batch<k>.log, and batches.tsv lists the batches (repeats, best logL, runtime).
"""
import argparse
import glob
import os
import re
import shutil
import sys

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
from summarize_gadma import ANSI, HEADING_OF, REPEAT_TOL, bounds_note  # noqa: E402
from demorigin_version import VERSION  # noqa: E402

HEADINGS = tuple(HEADING_OF.values())       # log-likelihood first


def read_log(d):
    p = os.path.join(d, "GADMA.log")
    return ANSI.sub("", open(p, errors="replace").read()) if os.path.exists(p) else ""


def table_lines(txt, heading):
    """Header line and raw row lines of the last table under heading (rows: 'Run k<TAB>logL<TAB>...')."""
    i = txt.rfind(heading)
    if i < 0:
        return None, []
    lines = txt[i:].splitlines()
    header = lines[1] if len(lines) > 1 else ""
    rows = []
    for line in lines[2:]:
        if not line.strip():
            break
        rows.append(line.rstrip("\n"))
    return header, rows


def row_ll(line):
    f = re.split(r"\t+|\s{2,}", line.strip())
    try:
        return float(f[1])
    except (ValueError, IndexError):
        return None


def row_score(line):
    """The CLAIC / AIC column of a score table's row (lower is better); infinity when GADMA has none."""
    f = re.split(r"\t+|\s{2,}", line.strip())
    try:
        return float(f[2].split()[0])
    except (ValueError, IndexError):
        return float("inf")


def renumber(line, offset):
    return re.sub(r"^(\s*Run\s+)(\d+)", lambda m: f"{m.group(1)}{int(m.group(2)) + offset}", line, count=1)


def repeat_lls(d):
    _, rows = table_lines(read_log(d), HEADINGS[0])
    return [v for v in (row_ll(r) for r in rows) if v is not None]


def at_best(lls):
    """(values within the tolerance of the best, that tolerance): the one rule for 'the repeats agree'."""
    top = max(lls)
    tol = max(1.0, REPEAT_TOL * abs(top))
    return sum(1 for v in lls if top - v <= tol), tol


def agreement(d, min_agree):
    lls = repeat_lls(d)
    if not lls:         # no result table to judge: more batches could not change that (the loop would never end)
        print(f"[demorigin] no result table in {d}/GADMA.log: repeat agreement not checked", file=sys.stderr)
        return 0, 0, 0
    return at_best(lls)[0], len(lls), min_agree


def repeat_dirs(d):
    return sorted((x for x in os.listdir(d) if x.isdigit() and os.path.isdir(os.path.join(d, x))), key=int)


def merge(main, batch):
    offset = max([int(x) for x in repeat_dirs(main)] or [0])
    k = 1 + len(glob.glob(os.path.join(main, "GADMA_batch*.log")))
    if k == 1 and os.path.exists(os.path.join(main, "GADMA.log")):
        shutil.copy(os.path.join(main, "GADMA.log"), os.path.join(main, "GADMA_batch1.log"))
        k = 2
    mtxt, btxt = read_log(main), read_log(batch)
    shutil.copy(os.path.join(batch, "GADMA.log"), os.path.join(main, f"GADMA_batch{k}.log"))
    # repeat folders, renumbered
    for r in repeat_dirs(batch):
        shutil.move(os.path.join(batch, r), os.path.join(main, str(int(r) + offset)))
    # archived logs of resumed batches (summarize_gadma reads resume_history/segment_*/<repeat>/)
    for seg in sorted(glob.glob(os.path.join(batch, "resume_history", "segment_*"))):
        dest = os.path.join(main, "resume_history", f"{os.path.basename(seg)}_batch{k}")
        for r in repeat_dirs(seg):
            os.makedirs(dest, exist_ok=True)
            shutil.move(os.path.join(seg, r), os.path.join(dest, str(int(r) + offset)))
    # merged result tables, appended to GADMA.log (the last table under each heading is the one read)
    merged = ["", f"[demorigin] repeats of {k} GADMA batches merged (batch {k}: repeats {offset + 1}-"
              f"{offset + len(repeat_lls(batch))})"]
    # each criterion has its own best model: the batch's files replace MAIN's only where the batch wins on it
    took = False
    for stem, h in HEADING_OF.items():
        hm, rm = table_lines(mtxt, h)
        hb, rb = table_lines(btxt, h)
        if not rm and not rb:
            continue
        if h == HEADINGS[0]:
            def cost(x):
                v = row_ll(x)
                return float("inf") if v is None else -v
        else:
            cost = row_score
        wins = bool(rb) and (not rm or min(map(cost, rb)) < min(map(cost, rm)))
        if wins:
            for f in glob.glob(os.path.join(batch, stem + "*")):
                shutil.copy(f, os.path.join(main, os.path.basename(f)))
            took = took or h == HEADINGS[0]
        merged += ["", h, hm or hb] + sorted(rm + [renumber(x, offset) for x in rb], key=cost)
        note = bounds_note(btxt if wins else mtxt, h)
        if note:
            merged += ["", note]
    with open(os.path.join(main, "GADMA.log"), "a") as fh:
        fh.write("\n".join(merged) + "\n")
    lm = [v for v in (row_ll(r) for r in table_lines(mtxt, HEADINGS[0])[1]) if v is not None]
    # runtime: sum over batches; resumes add up
    rt = []
    for d in (main, batch):
        p = os.path.join(d, "runtime.tsv")
        rt.append(open(p).read().split() if os.path.exists(p) else ["0", "0", "0"])
    with open(os.path.join(main, "runtime.tsv"), "w") as fh:
        fh.write(f"{int(float(rt[0][0])) + int(float(rt[1][0]))}\t{int(rt[0][1]) + int(rt[1][1])}\t"
                 f"{1 if rt[0][2] == '1' and rt[1][2] == '1' else 0}\n")
    with open(os.path.join(main, "batches.tsv"), "a") as fh:
        if os.path.getsize(os.path.join(main, "batches.tsv")) == 0:
            fh.write("batch\trepeats\tbest_loglik\truntime_seconds\n")
            fh.write(f"1\t{len(lm)}\t{max(lm) if lm else ''}\t{rt[0][0]}\n")
        lb = repeat_lls(batch)
        fh.write(f"{k}\t{len(lb)}\t{max(lb) if lb else ''}\t{rt[1][0]}\n")
    shutil.rmtree(batch, ignore_errors=True)
    return k, took


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--version", action="version", version=VERSION)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("agree")
    p.add_argument("dir")
    p.add_argument("--min-agree", type=int, default=3)
    p = sub.add_parser("merge")
    p.add_argument("main")
    p.add_argument("batch")
    a = ap.parse_args()
    if a.cmd == "agree":
        k, n, need = agreement(a.dir, a.min_agree)
        print(k, n, need)
    else:
        open(os.path.join(a.main, "batches.tsv"), "a").close()
        k, took = merge(a.main, a.batch)
        print(f"[demorigin] merged GADMA batch {k}" + (" (it holds the new best model)" if took else ""),
              file=sys.stderr)


if __name__ == "__main__":
    main()
