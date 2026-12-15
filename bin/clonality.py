#!/usr/bin/env python3
"""
clonality.py — multilocus linkage disequilibrium (standardised index of association, r̄d) per
population, as a check for clonal reproduction, selfing/inbreeding or hidden substructure.

Why: the site frequency spectrum models (GADMA, moments) assume random mating. Clonal propagation
(e.g. cultivated lineages), selfing or a population made of several isolated groups distort the
SFS in the same direction as a bottleneck. A population that looks bottlenecked AND shows strong
multilocus LD may owe its "bottleneck" to its mating system.

r̄d (Agapow & Burt 2001): for every pair of individuals, the distance at each locus is the
difference in allele dosage. With v_j the variance of locus j's distances over pairs and V_D the
variance of the summed distance,
    I_A = V_D / sum v_j - 1,      r̄d = (V_D - sum v_j) / (2 sum_{j<k} sqrt(v_j v_k)).
r̄d does not depend on the number of loci. Physically linked SNPs raise it in any population, so
it is also computed over pairs of loci in different linkage blocks only ("unlinked": different
contigs, or more than --block-bp apart on the same one), which physical linkage barely affects;
that version is the one flagged.

Significance: each locus is permuted independently among individuals (destroys all LD; the
random-mating null), --permutations times. 95% CI: block jackknife over linkage blocks.
Missing genotypes: loci with more than --max-missing missing in the population are dropped; the
remaining missing pairwise distances are replaced by that locus' mean distance.

Run on the analysis VCF (clone-corrected when --clone_correct, LD-thinned when --thin_window), so
repeated genotypes are already collapsed to one and r̄d measures LD among distinct genotypes.

Outputs: <out>_rbard.tsv, <out>_summary.json
"""
import argparse
import json
import random
import sys

import numpy as np

from demorigin_version import VERSION  # noqa: E402
from demorigin_io import open_any, read_popmap  # noqa: E402

FLAG_RBARD = 0.05      # r̄d among unlinked loci above this AND p < FLAG_P => flagged
FLAG_P = 0.01     # (with the default 199 permutations the smallest p is 0.005)


def load(vcf, ploidy):
    """Dosage matrix (samples x sites, -1 missing), contig and position of each site."""
    samples, cols, chroms, poss = None, [], [], []
    with open_any(vcf) as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                samples = line.rstrip("\n").split("\t")[9:]
                continue
            f = line.rstrip("\n").split("\t")
            fmt = f[8].split(":")
            if "GT" not in fmt or "," in f[4]:
                continue
            gi = fmt.index("GT")
            row = np.full(len(samples), -1, dtype=np.int8)
            for k, g in enumerate(f[9:]):
                gt = g.split(":")[gi].replace("|", "/").split("/")
                if "." in gt or any(x not in ("0", "1") for x in gt):
                    continue
                if ploidy == "1":
                    if len(set(gt)) > 1:
                        continue
                    row[k] = int(gt[0])
                else:
                    # haploid calls among diploid ones count as homozygous: one dosage scale (0..2)
                    row[k] = sum(int(x) for x in gt) * (2 if len(gt) == 1 else 1)
            cols.append(row)
            chroms.append(f[0])
            poss.append(int(f[1]))
    if samples is None:
        sys.exit("VCF has no #CHROM line")
    G = np.stack(cols, axis=1) if cols else np.zeros((len(samples), 0), np.int8)
    return samples, G, np.array(chroms), np.array(poss)


def pair_distances(X):
    """|dosage difference| for every pair of individuals x locus; missing -> locus mean."""
    n = X.shape[0]
    ia, ib = np.triu_indices(n, 1)
    A, B = X[ia].astype(np.float32), X[ib].astype(np.float32)
    miss = (A < 0) | (B < 0)
    d = np.abs(A - B)
    d[miss] = np.nan
    mu = np.nanmean(d, axis=0)
    d = np.where(miss, mu[None, :], d)
    return d


def stats_from(d, chrom_codes):
    """r̄d over all loci pairs and over pairs in different linkage blocks (chrom_codes); I_A."""
    v = d.var(axis=0)
    keep = v > 0
    d, v, cc = d[:, keep], v[keep], chrom_codes[keep]
    if d.shape[1] < 2:
        return None
    D = d.sum(axis=1)
    VD = D.var()
    sv, ss = v.sum(), np.sqrt(v).sum()
    num_all, den_all = VD - sv, ss ** 2 - sv
    num_w = den_w = 0.0
    for c in np.unique(cc):
        m = cc == c
        if m.sum() < 2:
            continue
        Dc = d[:, m].sum(axis=1)
        vc = v[m]
        num_w += Dc.var() - vc.sum()
        den_w += np.sqrt(vc).sum() ** 2 - vc.sum()
    num_b, den_b = num_all - num_w, den_all - den_w
    return {"rbard": num_all / den_all if den_all > 0 else np.nan,
            "rbard_unlinked": num_b / den_b if den_b > 0 else np.nan,
            "IA": VD / sv - 1 if sv > 0 else np.nan,
            "n_loci": int(d.shape[1]),
            "n_blocks": int(len(np.unique(cc))),
            "unlinked_share": float(den_b / den_all) if den_all > 0 else 0.0}


def analyse(X, chrom_codes, n_perm, rng):
    obs = stats_from(pair_distances(X), chrom_codes)
    if obs is None:
        return None
    ge_all = ge_b = 0
    for _ in range(n_perm):
        Xp = X.copy()
        for j in range(Xp.shape[1]):
            rng.shuffle(Xp[:, j])
        s = stats_from(pair_distances(Xp), chrom_codes)
        if s is None:
            continue
        ge_all += s["rbard"] >= obs["rbard"]
        ge_b += np.isfinite(obs["rbard_unlinked"]) and s["rbard_unlinked"] >= obs["rbard_unlinked"]
    obs["p_rbard"] = (1 + ge_all) / (1 + n_perm)
    obs["p_rbard_unlinked"] = (1 + ge_b) / (1 + n_perm) if np.isfinite(obs["rbard_unlinked"]) else np.nan
    # 95% CI: block jackknife (linkage blocks when there are >= 10, else 20 consecutive groups of
    # loci). Resampling loci with replacement would duplicate loci, and duplicates are perfectly
    # linked, which biases r̄d upwards.
    d = pair_distances(X)
    m = d.shape[1]
    blocks = chrom_codes if len(np.unique(chrom_codes)) >= 10 else (np.arange(m) * 20 // max(m, 1))
    ub = np.unique(blocks)
    jk, jku = [], []
    for b in ub:
        keep = blocks != b
        s = stats_from(d[:, keep], chrom_codes[keep])
        if s:
            jk.append(s["rbard"])
            jku.append(s["rbard_unlinked"])

    def jci(vals, est):
        v = np.array(vals, float)
        v = v[np.isfinite(v)]
        if len(v) < 3 or not np.isfinite(est):
            return np.nan, np.nan
        g = len(v)
        se = np.sqrt((g - 1) / g * ((v - v.mean()) ** 2).sum())
        return est - 1.96 * se, est + 1.96 * se
    obs["rbard_ci95_low"], obs["rbard_ci95_high"] = jci(jk, obs["rbard"])
    obs["rbard_unlinked_ci95_low"], obs["rbard_unlinked_ci95_high"] = jci(jku, obs["rbard_unlinked"])
    obs["jackknife_blocks"] = int(len(ub))
    return obs


def clean(x):
    """JSON-safe: NaN -> null, numpy scalars -> Python."""
    if isinstance(x, dict):
        return {k: clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if isinstance(x, (np.bool_, bool)):
        return bool(x)
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (float, np.floating)):
        return float(x) if np.isfinite(x) else None
    return x


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--popmap", required=True)
    ap.add_argument("--outgroup", default=None)
    ap.add_argument("--ploidy", choices=["auto", "1", "2", "haploid", "diploid"], default="auto")
    ap.add_argument("--max-missing", type=float, default=0.2)
    ap.add_argument("--max-loci", type=int, default=5000)
    ap.add_argument("--block-bp", type=int, default=100000,
                    help="loci in different windows of this size (or on different contigs) count as unlinked")
    ap.add_argument("--min-samples", type=int, default=5)
    ap.add_argument("--permutations", type=int, default=199)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--out", default="clonality")
    ap.add_argument("--version", action="version", version=VERSION)
    a = ap.parse_args()
    a.ploidy = {"haploid": "1", "diploid": "2"}.get(a.ploidy, a.ploidy)

    samples, G, chroms, poss = load(a.vcf, a.ploidy)
    # linkage blocks: loci on different contigs, or more than --block-bp apart on one, count as unlinked
    blocks_all = np.array([f"{c}:{p // a.block_bp}" for c, p in zip(chroms, poss)])
    pm = read_popmap(a.popmap)
    pops = sorted({p for s, p in pm.items() if s in samples and p != a.outgroup})
    rng = np.random.default_rng(a.seed)
    rows = []
    for pop in pops:
        idx = [i for i, s in enumerate(samples) if pm.get(s) == pop]
        row = {"population": pop, "n_samples": len(idx)}
        if len(idx) < a.min_samples:
            row["note"] = f"fewer than {a.min_samples} samples"
            rows.append(row)
            continue
        X = G[idx]
        called = X >= 0
        miss = 1 - called.mean(axis=0)
        Xf = np.where(called, X, np.nan).astype(float)
        with np.errstate(all="ignore"):
            poly = np.nanvar(Xf, axis=0) > 0
        loci = np.where((miss <= a.max_missing) & poly)[0]
        if len(loci) > a.max_loci:
            loci = np.sort(np.array(random.Random(a.seed).sample(list(loci), a.max_loci)))
        if len(loci) < 10:
            row["note"] = "fewer than 10 usable polymorphic loci"
            rows.append(row)
            continue
        _, codes = np.unique(blocks_all[loci], return_inverse=True)
        res = analyse(X[:, loci], codes, a.permutations, rng)
        if res is None:
            row["note"] = "no variable loci"
            rows.append(row)
            continue
        row.update(res)
        ru, pu = res.get("rbard_unlinked"), res.get("p_rbard_unlinked")
        row["flag"] = bool(np.isfinite(ru) and ru > FLAG_RBARD and pu <= FLAG_P)
        if res["n_blocks"] < 2 or res["unlinked_share"] < 0.5:
            row["note"] = ("loci in too few linkage blocks for the unlinked version; r̄d over all loci includes "
                           "physical linkage")
        rows.append(row)

    cols = ["population", "n_samples", "n_loci", "n_blocks", "rbard", "rbard_ci95_low", "rbard_ci95_high",
            "p_rbard", "rbard_unlinked", "rbard_unlinked_ci95_low", "rbard_unlinked_ci95_high",
            "p_rbard_unlinked", "IA", "flag", "note"]
    with open(a.out + "_rbard.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(f"{r[c]:.4g}" if isinstance(r.get(c), float) else str(r.get(c, "")) for c in cols) + "\n")
    flagged = [r["population"] for r in rows if r.get("flag")]
    summ = {"version": VERSION, "method": "standardised index of association r̄d (Agapow & Burt 2001)",
            "flag_rule": (f"r̄d between loci in different linkage blocks (different contigs or > {a.block_bp} bp apart) "
                          f"> {FLAG_RBARD} and permutation p <= {FLAG_P}"),
            "block_bp": a.block_bp,
            "permutations": a.permutations, "max_missing": a.max_missing, "max_loci": a.max_loci,
            "flagged": flagged, "populations": rows}
    with open(a.out + "_summary.json", "w") as fh:
        json.dump(clean(summ), fh, indent=2)
    print(json.dumps({"flagged": flagged, "n_populations": len(rows)}))


if __name__ == "__main__":
    main()
