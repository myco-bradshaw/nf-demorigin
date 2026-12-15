#!/usr/bin/env python3
"""Check a `-profile test_calling` run against the simulated truth (tests/data/calling).

  python tests/check_truth.py results_test_calling [--truth tests/data/calling/truth.vcf]

The simulation (tests/make_reads_test.py) plants: PCR duplicates at 1 + Poisson(0.3) copies (expected
duplicate share 0.3/1.3 = 0.231), two damaged historical samples (P1_3 with two libraries, P2_3 by
year), and P2_2 contaminated with 25% of P0_0. Exit status 1 lists every failed expectation.
"""
import argparse
import csv
import gzip
import json
import os
import sys

HIST = {"P1_3", "P2_3"}
MIXED = {"P2_2"}
DUP_TRUE = 0.3 / 1.3


def read_vcf(path):
    op = gzip.open if path.endswith(".gz") else open
    sites, samples = {}, None
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            f = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                samples = f[9:]
                continue
            if len(f[3]) != 1 or len(f[4]) != 1:
                continue
            gi = f[8].split(":").index("GT")
            gts = {}
            for s, v in zip(samples, f[9:]):
                g = v.split(":")[gi].replace("|", "/")
                gts[s] = None if "." in g else tuple(sorted(int(x) for x in g.split("/")))
            sites[(f[0], int(f[1]))] = (f[3], f[4], gts)
    return sites, samples


def find(root, name):
    for d, _, fs in os.walk(root):
        if name in fs:
            return os.path.join(d, name)
    return None


def main():
    here = os.path.dirname(os.path.realpath(__file__))
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("outdir")
    ap.add_argument("--truth", default=os.path.join(here, "data", "calling", "truth.vcf"))
    a = ap.parse_args()
    fails, notes = [], []

    def check(ok, msg):
        (notes if ok else fails).append(("PASS  " if ok else "FAIL  ") + msg)

    truth, _ = read_vcf(a.truth)
    call, cs = read_vcf(find(a.outdir, "cohort.vcf.gz"))
    tp = [k for k in call if k in truth and call[k][1] == truth[k][1]]
    recall, precision = len(tp) / len(truth), len(tp) / max(1, len(call))
    check(recall >= 0.97, f"SNP recall {recall:.3f} >= 0.97")
    check(precision >= 0.95, f"SNP precision {precision:.3f} >= 0.95")
    for s in cs:
        n = ok = 0
        for k in tp:
            g = call[k][2].get(s)
            if g is not None:
                n += 1
                ok += g == tuple(sorted(truth[k][2][s]))
        conc = ok / max(1, n)
        if s in MIXED:
            check(conc < 0.97, f"{s} (contaminated) concordance {conc:.3f} is visibly reduced")
        else:
            check(conc >= 0.97, f"{s} concordance {conc:.3f} >= 0.97")
    dmg = sum(1 for k, (r, al, gts) in call.items() if k not in truth and (r, al) in (("C", "T"), ("G", "A"))
              and {s for s, g in gts.items() if g and max(g) > 0} <= HIST
              and any(g and max(g) > 0 for g in gts.values()))
    check(dmg <= 6, f"damage-type false SNPs private to historical samples: {dmg} <= 6")

    rows = {r["sample"]: r for r in csv.DictReader(open(find(a.outdir, "read_mapping_qc.tsv")), delimiter="\t")}
    for s, r in rows.items():
        dup = float(r["duplicate_rate"])
        check(abs(dup - DUP_TRUE) <= 0.015, f"{s} duplicate rate {dup:.3f} within 0.015 of {DUP_TRUE:.3f}")
        m = int(r["mask_bp"] or 0)
        check((5 <= m <= 9) if s in HIST else m == 0, f"{s} damage mask {m} bp ({'5-9' if s in HIST else '0'} expected)")

    sq = {r["sample"]: r for r in csv.DictReader(open(find(a.outdir, "sample_qc.tsv")), delimiter="\t")}
    for s in sorted(HIST):
        st = sq.get(s, {}).get("status")
        check(st == "keep", f"historical sample {s} passes sample QC (status {st}: {sq.get(s, {}).get('reason', '')})")

    gq = json.load(open(find(a.outdir, "genotype_qc_summary.json")))
    excl = json.load(open(find(a.outdir, "mixture_qc_summary.json"))) if find(a.outdir, "mixture_qc_summary.json") else {}
    flagged = set(gq.get("mixed_samples", [])) | set(excl.get("mixed_samples", []))
    check(flagged == MIXED, f"mixed samples flagged {sorted(flagged)} == {sorted(MIXED)}")
    check(not gq.get("reference_bias_signal"), "no reference-bias signal (reference is ancestral to all)")
    pi = (gq.get("diversity_per_bp") or {}).get("P0")
    check(pi is not None and 0.003 <= pi <= 0.006, f"P0 pi per callable bp {pi} in [0.003, 0.006] (theta 0.004)")

    cal = json.load(open(find(a.outdir, "callable_sites.json")))
    fr = cal.get("joint_callable_fraction", 0)
    check(0.6 <= fr <= 0.95, f"jointly callable fraction {fr:.2f} in [0.6, 0.95]")

    print("\n".join(notes + fails))
    print(f"\n{len(notes)} passed, {len(fails)} failed")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
