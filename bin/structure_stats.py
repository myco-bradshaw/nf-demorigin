#!/usr/bin/env python3
"""
structure_stats.py — f-statistics (Patterson et al. 2012) and TreeMix input.

  f3(C; A, B)    admixture test: significantly negative => C is admixed between
                 sources related to A and B (unbiased estimator, needs >= 2 chromosomes in C)
  f3(Out; X, Y)  outgroup f3: shared drift between X and Y since splitting from the outgroup
  f4(W, X; Y, Z) and Patterson's D: tree-ness tests; with W = outgroup,
                 f4(Out, X; Y, Z) != 0 => X shares more drift with Y (or Z) than the tree allows
All SEs by delete-one-block jackknife over genomic blocks.

The outgroup is either a popmap population with samples in the VCF (--outgroup), or,
when alleles are polarised (--ancestral aa|outgroup), an 'ANCESTRAL' pseudo-population
carrying the ancestral allele at every site (frequency 0 for the derived allele).

Outputs: <out>_f3_admixture.tsv, <out>_f3_outgroup.tsv, <out>_f4.tsv,
         <out>_treemix.frq.gz, <out>_fstats_summary.json
"""
import argparse
import gzip
import itertools
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
from demorigin_tools import load_counts, read_popmap  # noqa: E402

from demorigin_version import VERSION  # noqa: E402,F401  (single source of the version)


def jackknife(num, den, blocks):
    """Ratio-of-sums statistic with delete-one-block jackknife SE.
    num, den: per-site arrays; blocks: per-site block ids."""
    ub, inv = np.unique(blocks, return_inverse=True)
    g = len(ub)
    Nb = np.bincount(inv, weights=num, minlength=g)
    Db = np.bincount(inv, weights=den, minlength=g)
    N, D = Nb.sum(), Db.sum()
    if D == 0:
        return float("nan"), float("nan")
    est = N / D
    if g < 2:
        return float(est), float("nan")
    loo = (N - Nb) / np.where(D - Db == 0, np.nan, D - Db)
    loo = loo[np.isfinite(loo)]
    se = np.sqrt((len(loo) - 1) / len(loo) * ((loo - loo.mean()) ** 2).sum()) if len(loo) > 1 else float("nan")
    return float(est), float(se)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--popmap", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--ancestral", choices=["outgroup", "aa", "ref", "none"], default="none")
    ap.add_argument("--outgroup", default=None, help="popmap population holding outgroup samples")
    ap.add_argument("--ploidy", default="auto")
    ap.add_argument("--block-bp", type=int, default=500000)
    ap.add_argument("--version", action="version", version=VERSION)
    a = ap.parse_args()
    a.ploidy = {"haploid": "1", "diploid": "2"}.get(a.ploidy, a.ploidy)

    pm = read_popmap(a.popmap)
    ingroup = [p for p in dict.fromkeys(pm.values()) if p != a.outgroup]
    has_out_samples = bool(a.outgroup) and a.outgroup in pm.values()
    pops = ingroup + ([a.outgroup] if has_out_samples else [])
    polarised = a.ancestral != "none"
    # derived-allele counts when polarised (outgroup samples still loaded as a population), else ALT counts
    data = load_counts(a.vcf, pm, pops, a.ancestral if polarised else "none",
                       a.outgroup if a.ancestral == "outgroup" else None, a.ploidy)
    S = len(data["pos"])
    freq = {p: np.where(data["n"][p] > 0, data["d"][p] / np.maximum(data["n"][p], 1), np.nan) for p in pops}
    nn = {p: data["n"][p].astype(float) for p in pops}
    out_name = None
    if has_out_samples:
        out_name = a.outgroup
    elif polarised:
        out_name = "ANCESTRAL"
        freq[out_name] = np.zeros(S)
        nn[out_name] = np.ones(S)
        pops = pops + [out_name]
    blocks = np.array([hash((c, p // a.block_bp)) for c, p in zip(data["chrom"], data["pos"])])
    nblocks = len(np.unique(blocks))

    # ---- f3 admixture tests  f3(C; A, B), C ingroup with >= 2 chromosomes
    f3rows = []
    for C in ingroup:
        for A, B in itertools.combinations([p for p in pops if p != C], 2):
            ok = (nn[C] >= 2) & np.isfinite(freq[A]) & np.isfinite(freq[B]) & np.isfinite(freq[C])
            if ok.sum() < 100:
                continue
            c, x, y, n = freq[C][ok], freq[A][ok], freq[B][ok], nn[C][ok]
            t = (c - x) * (c - y) - c * (1 - c) / (n - 1)
            het = 2 * c * (1 - c) * n / (n - 1)  # normalisation as in qp3Pop
            est, se = jackknife(t, np.ones_like(t), blocks[ok])
            norm, nse = jackknife(t, het, blocks[ok])
            f3rows.append({"target": C, "source_1": A, "source_2": B, "f3": est, "se": se,
                           "z": est / se if se and se > 0 else float("nan"),
                           "f3_normalised": norm, "sites": int(ok.sum())})
    f3rows.sort(key=lambda r: r["z"] if np.isfinite(r["z"]) else 1e9)

    # ---- outgroup f3 (shared drift)
    of3 = []
    if out_name:
        for X, Y in itertools.combinations(ingroup, 2):
            ok = np.isfinite(freq[X]) & np.isfinite(freq[Y]) & np.isfinite(freq[out_name])
            o, x, y = freq[out_name][ok], freq[X][ok], freq[Y][ok]
            t = (o - x) * (o - y)
            if out_name != "ANCESTRAL":
                n = nn[out_name][ok]
                t = t - np.where(n >= 2, o * (1 - o) / np.maximum(n - 1, 1), 0)
            est, se = jackknife(t, np.ones_like(t), blocks[ok])
            of3.append({"pop_1": X, "pop_2": Y, "outgroup": out_name, "f3": est, "se": se,
                        "z": est / se if se and se > 0 else float("nan"), "sites": int(ok.sum())})
        of3.sort(key=lambda r: -r["f3"])

    # ---- f4 / D for every distinct split of every 4 populations
    f4rows = []
    for quad in itertools.combinations(pops, 4):
        for (W, X), (Y, Z) in (((quad[0], quad[1]), (quad[2], quad[3])),
                               ((quad[0], quad[2]), (quad[1], quad[3])),
                               ((quad[0], quad[3]), (quad[1], quad[2]))):
            if out_name and out_name in (X, Y, Z):  # put the outgroup in position W
                if out_name == X:
                    W, X = X, W
                elif out_name in (Y, Z):
                    (W, X), (Y, Z) = (Y, Z), (W, X)
                    if out_name == X:
                        W, X = X, W
            ok = np.isfinite(freq[W]) & np.isfinite(freq[X]) & np.isfinite(freq[Y]) & np.isfinite(freq[Z])
            if ok.sum() < 100:
                continue
            w, x, y, z = freq[W][ok], freq[X][ok], freq[Y][ok], freq[Z][ok]
            num = (w - x) * (y - z)
            den = (w + x - 2 * w * x) * (y + z - 2 * y * z)
            est, se = jackknife(num, np.ones_like(num), blocks[ok])
            D, Dse = jackknife(num, den, blocks[ok])
            f4rows.append({"W": W, "X": X, "Y": Y, "Z": Z, "f4": est, "se": se,
                           "z": est / se if se and se > 0 else float("nan"),
                           "D": D, "D_se": Dse, "D_z": D / Dse if Dse and Dse > 0 else float("nan"),
                           "sites": int(ok.sum()),
                           "reading": (f"{X} closer to {Y if est < 0 else Z}" if out_name == W else "")})
    f4rows.sort(key=lambda r: -abs(r["z"]) if np.isfinite(r["z"]) else 0)

    def wtsv(path, rows):
        with open(path, "w") as fh:
            if not rows:
                return
            cols = list(rows[0])
            fh.write("\t".join(cols) + "\n")
            for r in rows:
                fh.write("\t".join(f"{r[c]:.6g}" if isinstance(r[c], float) else str(r[c]) for c in cols) + "\n")
    wtsv(a.out + "_f3_admixture.tsv", f3rows)
    wtsv(a.out + "_f3_outgroup.tsv", of3)
    wtsv(a.out + "_f4.tsv", f4rows)

    # ---- TreeMix input: counts per population, sites with data in every population
    tm_pops = ingroup + ([out_name] if out_name else [])
    ok = np.all([nn[p] > 0 for p in tm_pops], axis=0)
    with gzip.open(a.out + "_treemix.frq.gz", "wt") as fh:
        fh.write(" ".join(tm_pops) + "\n")
        for s in np.nonzero(ok)[0]:
            row = []
            for p in tm_pops:
                if p == "ANCESTRAL":
                    row.append("1,0")
                else:
                    n, d = int(data["n"][p][s]), int(data["d"][p][s])
                    row.append(f"{n - d},{d}")
            fh.write(" ".join(row) + "\n")

    summ = {"version": VERSION, "sites": S, "blocks": nblocks, "block_bp": a.block_bp,
            "outgroup": out_name, "polarised": polarised, "treemix_sites": int(ok.sum()),
            "treemix_root": out_name,
            "significant_admixture_f3": [r for r in f3rows if np.isfinite(r["z"]) and r["z"] < -3][:20],
            "note": "f3 z < -3: target admixed. |f4 z| > 3: populations not related as a simple tree."}
    if nblocks < 30:
        summ["warning"] = f"only {nblocks} jackknife blocks; reduce --block-bp for reliable SEs"
    with open(a.out + "_fstats_summary.json", "w") as fh:
        json.dump(summ, fh, indent=2)
    print(json.dumps({k: summ[k] for k in ("sites", "blocks", "outgroup", "treemix_sites")}),
          f"| significant admixture f3: {len(summ['significant_admixture_f3'])}")


if __name__ == "__main__":
    main()
