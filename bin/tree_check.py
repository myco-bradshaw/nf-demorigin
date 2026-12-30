#!/usr/bin/env python3
"""
tree_check.py - which rooted tree do three populations support, before any model is fitted?

GADMA takes the tree of a population set as given: the first label splits off first, the other two are
closest relatives. Three populations have three such trees. This reads the tree from the same joint spectrum
GADMA is fitted to, and its block-bootstrap spectra, with two statistics that need no demographic model:

  difference   mean pairwise difference between two populations per SNP (dXY; Nei & Li 1979). The closest pair
               has the smallest. Drift inside a population after the split does not change it, and neither does
               the choice of ancestral allele, but genotyping errors or DNA damage in one population raise its
               difference from both others and can make it look like the outsider.
  shared       mean product of the two populations' derived-allele frequencies (outgroup f3 with the ancestral
               allele as outgroup; Patterson et al. 2012). The closest pair has the largest. Errors private to
               one population hardly change it, but it needs polarised alleles (an unfolded spectrum).

The tree is "clear" only when both statistics (the first alone for a folded spectrum) give the same closest pair
in at least --min-support of the bootstrap spectra. Otherwise every tree is kept for GADMA to compare.

Also reported: Hudson's Fst of each pair (Hudson et al. 1992, ratio of averages; Bhatia et al. 2013), and whether
the first-splitting population shares equally much with the other two (f4(ancestral, first; second, third) and its
bootstrap z). In a tree without later gene flow it does, so a large |z| is a sign of gene flow.

    tree_check.py --fs SET.fs --bootstrap SET_bootstrap --set-id SET --out SET
writes SET.tree_check.tsv (a row per pair) and SET.tree_check.json (the reading).
"""
import argparse
import csv
import glob
import json
import os
import sys

import numpy as np

from demorigin_version import VERSION

PAIRS = ((0, 1), (0, 2), (1, 2))      # pair k leaves out population OTHER[k], which then splits first
OTHER = (2, 1, 0)
LOW_FST = 0.05                        # below this the closest pair is barely distinct


def read_fs(path):
    """(populations, folded, spectrum with masked cells set to 0) of a dadi / moments .fs file."""
    with open(path) as fh:
        lines = [l for l in fh if l.strip() and not l.startswith("#")]
    head = lines[0].split('"')
    first = head[0].split()
    dims = [int(x) for x in first if x.isdigit()]
    data = np.array(lines[1].split(), dtype=float).reshape(dims)
    if len(lines) > 2:
        data[np.array(lines[2].split(), dtype=int).reshape(dims) == 1] = 0.0
    data[~np.isfinite(data)] = 0.0
    data.flat[0] = data.flat[-1] = 0.0          # sites fixed in every population say nothing about the tree
    return head[1::2], "folded" in first, data


def tree_stats(S):
    """Per-SNP difference, Fst and shared derived frequency of each pair in PAIRS, and the number of SNPs."""
    total = S.sum()
    if total <= 0:
        return None
    n = [d - 1 for d in S.shape]
    p = [np.arange(d) / (d - 1) for d in S.shape]
    diff, fst, shared, within = [], [], [], []
    for k in range(3):
        m = S.sum(axis=tuple(j for j in range(3) if j != k))
        within.append(float((m * 2 * p[k] * (1 - p[k])).sum()) * n[k] / max(n[k] - 1, 1) / total)
    for k, (x, y) in enumerate(PAIRS):
        m = S.sum(axis=OTHER[k])                # x < y, so the axes stay in order
        px, py = p[x][:, None], p[y][None, :]
        d = float((m * (px * (1 - py) + py * (1 - px))).sum() / total)
        diff.append(d)
        fst.append(1 - (within[x] + within[y]) / 2 / d if d > 0 else float("nan"))
        shared.append(float((m * px * py).sum() / total))
    return {"difference": diff, "fst": fst, "shared": shared, "snps": float(total)}


def check(S, boots, pops, folded=False, min_support=0.95, set_id=None):
    """(rows, summary) for one set of three populations."""
    set_id = set_id or "-".join(pops)
    base = {"set_id": set_id, "populations": list(pops), "folded": bool(folded), "min_support": min_support}
    st = tree_stats(S)
    if st is None:
        return [], {**base, "status": "no data", "first": None, "closest_pair": None, "keep_first": list(pops),
                    "n_bootstrap": 0, "snps": 0.0, "note": "the spectrum holds no polymorphic SNP"}
    bs = [b for b in (tree_stats(b) for b in boots) if b]
    nb = len(bs)
    k_diff = int(np.argmin(st["difference"]))
    k_shared = int(np.argmax(st["shared"]))
    sup_diff = [sum(int(np.argmin(b["difference"])) == k for b in bs) / nb if nb else None for k in range(3)]
    sup_shared = [sum(int(np.argmax(b["shared"])) == k for b in bs) / nb if nb else None for k in range(3)]

    k = k_diff
    if not nb:
        status, support = "no bootstrap", None
        note = "no bootstrap spectra (--n_bootstrap 0): the support for the tree is unknown"
    else:
        support = sup_diff[k] if folded else min(sup_diff[k], sup_shared[k])
        if not folded and k_shared != k_diff:
            status = "conflict"
            note = ("the two statistics disagree: the smallest difference is "
                    f"{pops[PAIRS[k_diff][0]]} + {pops[PAIRS[k_diff][1]]}, the most shared derived alleles "
                    f"{pops[PAIRS[k_shared][0]]} + {pops[PAIRS[k_shared][1]]}. Gene flow, or more genotyping errors "
                    "or DNA damage in one population, can do this")
        elif support >= min_support:
            status, note = "clear", ""
        else:
            status = "unclear"
            note = f"no pair is closest in {min_support:.0%} of the bootstrap spectra"
    first = pops[OTHER[k]]
    pair = [pops[PAIRS[k][0]], pops[PAIRS[k][1]]]

    # f4(ancestral, first; second, third): 0 in a tree without later gene flow
    f4 = f4_z = None
    if not folded:
        ix = {frozenset(pr): j for j, pr in enumerate(PAIRS)}
        o, (x, y) = OTHER[k], PAIRS[k]
        kx, ky = ix[frozenset((o, x))], ix[frozenset((o, y))]
        f4 = st["shared"][kx] - st["shared"][ky]
        if nb > 1:
            sd = float(np.std([b["shared"][kx] - b["shared"][ky] for b in bs], ddof=1))
            f4_z = f4 / sd if sd > 0 else None

    rows = []
    for j, (x, y) in enumerate(PAIRS):
        rows.append({"set_id": set_id, "pair": f"{pops[x]}|{pops[y]}", "splits_first_if_closest": pops[OTHER[j]],
                     "difference": st["difference"][j], "fst": st["fst"][j],
                     "shared_derived": None if folded else st["shared"][j],
                     "support_difference": sup_diff[j], "support_shared": None if folded else sup_shared[j],
                     "closest": "yes" if j == k else "no", "status": status, "snps": st["snps"], "n_bootstrap": nb})
    summary = {**base, "status": status, "first": first, "closest_pair": pair, "support": support,
               "support_difference": sup_diff[k], "support_shared": None if folded else sup_shared[k],
               "fst_closest": st["fst"][k], "barely_distinct": bool(st["fst"][k] < LOW_FST),
               "f4_first": f4, "f4_first_z": f4_z, "f4_populations": pair, "n_bootstrap": nb, "snps": st["snps"],
               "first_by_shared": None if folded else pops[OTHER[k_shared]],
               "newick": f"({first},({pair[0]},{pair[1]}));", "note": note,
               # what --topologies supported fits: GADMA's first label
               "keep_first": [first] if status == "clear" else list(pops)}
    return rows, summary


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fs", required=True, help="joint spectrum of three populations (dadi / moments format)")
    ap.add_argument("--bootstrap", default=None, help="folder of block-bootstrap spectra (*.fs)")
    ap.add_argument("--set-id", default=None)
    ap.add_argument("--min-support", type=float, default=0.95,
                    help="share of bootstrap spectra that must give the same closest pair")
    ap.add_argument("--out", required=True, help="output prefix")
    ap.add_argument("--version", action="version", version=VERSION)
    a = ap.parse_args()
    pops, folded, S = read_fs(a.fs)
    if S.ndim != 3:
        sys.exit(f"tree_check.py: {a.fs} has {S.ndim} population(s); a tree needs three")
    boots = [read_fs(f)[2] for f in sorted(glob.glob(os.path.join(a.bootstrap, "*.fs")))] if a.bootstrap else []
    rows, summary = check(S, boots, pops, folded, a.min_support, a.set_id)
    with open(a.out + ".tree_check.json", "w") as fh:
        json.dump(summary, fh, indent=1)
    with open(a.out + ".tree_check.tsv", "w", newline="") as fh:
        if rows:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
            w.writeheader()
            for r in rows:
                w.writerow({k: "" if v is None else f"{v:.6g}" if isinstance(v, float) else v for k, v in r.items()})
    print(json.dumps({k: summary[k] for k in ("set_id", "status", "first", "closest_pair", "n_bootstrap")}))


if __name__ == "__main__":
    main()
