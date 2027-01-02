#!/usr/bin/env python3
"""
vcf_sample_qc.py — sample-level QC for demorigin.

  * reconciles VCF samples with the popmap (unassigned / absent samples)
  * per-sample missingness, heterozygosity and depth (from `bcftools stats -s -`)
  * removes samples above --max-sample-missing
  * clone correction: pairwise genetic distance on a random subset of SNPs,
    single-linkage groups at <= --clone-threshold, one representative kept
    (lowest missingness). Essential for clonal / selfing organisms.
  * flags possible population mislabels (sample closer to another population)
  * PCA of the retained ingroup samples (checks the popmap visually)
  * ploidy sanity check (haploid genomes called as diploid)

Outputs (in --outdir): sample_qc.tsv, keep_samples.txt, popmap.qc.txt,
clone_groups.tsv, pca.tsv, qc_summary.json, figures/*.png|pdf
"""
import argparse
import itertools
import json
import math
import os
import random
import sys
from collections import defaultdict

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from demorigin_version import VERSION  # noqa: E402,F401  (single source of the version)
from demorigin_io import open_any, read_popmap, read_years  # noqa: E402
INK, MUTED, ACCENT = "#1f2933", "#9aa5b1", "#c2410c"


def read_psc(stats_path):
    """Per-sample counts from `bcftools stats -s -` (PSC lines)."""
    out = {}
    with open(stats_path) as fh:
        for line in fh:
            if not line.startswith("PSC\t"):
                continue
            f = line.rstrip("\n").split("\t")
            # PSC id sample nRefHom nNonRefHom nHets nTs nTv nIndels avgDepth nSingletons nHapRef nHapAlt nMissing
            hom_r, hom_a, het = int(f[3]), int(f[4]), int(f[5])
            hap_r = int(f[11]) if len(f) > 11 else 0
            hap_a = int(f[12]) if len(f) > 12 else 0
            miss = int(f[13]) if len(f) > 13 else 0
            called = hom_r + hom_a + het + hap_r + hap_a
            out[f[2]] = {"called": called, "missing": miss, "het": het,
                         "hap": hap_r + hap_a, "mean_depth": float(f[9])}
    return out


def count_sites(vcf):
    n = 0
    with open_any(vcf) as fh:
        for line in fh:
            if line[0] != "#":
                n += 1
    return n


TRANSITIONS = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}


SAMPLE_PLOIDY = {}   # sample -> most common number of alleles per called genotype (filled by load_dosages)


def load_dosages(vcf, max_sites, ploidy, seed, return_tv=False):
    """Dosage matrix (samples x sites) on a random subset of sites.
    Values: alt allele count (0..ploidy), -1 missing. Returns (samples, G, ploidy_max, total)
    and, with return_tv, a boolean mask of transversion sites (False when bases are not ACGT)."""
    total = count_sites(vcf)
    keep_p = min(1.0, max_sites / max(total, 1))
    rng = random.Random(seed)
    samples, cols, lens, tvs = None, [], [], []
    pmax = 1
    with open_any(vcf) as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                samples = line.rstrip("\n").split("\t")[9:]
                continue
            if rng.random() > keep_p:
                continue
            f = line.rstrip("\n").split("\t")
            fmt = f[8].split(":")
            if "GT" not in fmt:
                continue
            gi = fmt.index("GT")
            ref, alt = f[3].upper(), f[4].upper()
            tvs.append(ref in "ACGT" and alt in "ACGT" and len(ref) == 1 and len(alt) == 1
                       and (ref, alt) not in TRANSITIONS)
            row = np.full(len(samples), -1, dtype=np.int8)
            ln = np.ones(len(samples), dtype=np.int8)
            for k, g in enumerate(f[9:]):
                gt = g.split(":")[gi].replace("|", "/").split("/")
                if "." in gt or any(a not in ("0", "1") for a in gt):
                    continue
                if ploidy == "1":
                    if len(set(gt)) > 1:
                        continue
                    row[k] = int(gt[0])
                else:
                    row[k] = sum(int(a) for a in gt)
                    ln[k] = len(gt)
                    pmax = max(pmax, len(gt))
            cols.append(row)
            lens.append(ln)
    if samples is None:
        sys.exit("VCF has no #CHROM line")
    G = np.stack(cols, axis=1) if cols else np.zeros((len(samples), 0), np.int8)
    if cols:
        L0 = np.stack(lens, axis=1)
        for k, smp in enumerate(samples):
            c = L0[k][G[k] >= 0]
            SAMPLE_PLOIDY[smp] = 1 if ploidy == "1" else (int(np.bincount(c).argmax()) if c.size else 2)
    if cols and ploidy != "1" and pmax > 1:
        # mixed ploidy (haploid samples among diploid ones): a haploid call stands for a homozygous one, so
        # dosages share one scale (0..pmax) in the distances, clone groups and PCA
        L = np.stack(lens, axis=1)
        called = G >= 0
        G = np.where(called, np.rint(G.astype(float) * pmax / L), -1).astype(np.int8)
    if return_tv:
        return samples, G, (1 if ploidy == "1" else pmax), total, np.array(tvs, dtype=bool)
    return samples, G, (1 if ploidy == "1" else pmax), total


def pairwise_distance(G, pmax, min_overlap):
    S = G.shape[0]
    D = np.full((S, S), np.nan)
    N = np.zeros((S, S), int)
    called = G >= 0
    Gf = G.astype(np.float32)
    for i in range(S):
        both = called[i][None, :] & called[i:]
        diff = np.abs(Gf[i][None, :] - Gf[i:]) * both
        n = both.sum(1)
        d = np.where(n >= min_overlap, diff.sum(1) / np.maximum(n, 1) / pmax, np.nan)
        D[i, i:] = d
        D[i:, i] = d
        N[i, i:] = n
        N[i:, i] = n
    return D, N


def relatedness(names, G, pmax, pops, min_overlap=500, min_pop=4, ploidy=None):
    """Pairwise relatedness within populations, for haploid, diploid and mixed samples.

    x = alt-allele fraction of a genotype (0, 1/2, 1; a haploid call is 0 or 1). The chance that a random
    allele of i differs from a random allele of j is m_ij = mean[x_i(1-x_j) + x_j(1-x_i)] over the sites
    both are called at. Its expectation for unrelated samples is computed on the same sites and
    *conditional on each sample's genotype class there*: a diploid called homozygous carries the alt allele
    with probability p^2 / (p^2 + q^2), a heterozygote has x = 1/2, a haploid call is alt with probability p
    (p: the population's allele frequency without i and j). That makes the expectation exact whatever the
    genotype-dependent missingness: low-coverage and museum specimens lose heterozygous calls to the
    genotype-quality filter, so they are called mostly where they are homozygous, and an expectation
    ignoring that makes them look related to everyone.

    kinship phi_ij = 1 - (m_ij / E_ij) / c, with c the median ratio m/E over the population's pairs (a
    calibration that assumes most pairs are unrelated); relatedness r = phi_ij / sqrt(phi_i phi_j), with the
    nominal self-kinship of an outbred sample (0.5 diploid, 1 haploid; estimating it would suffer the same
    dropout). r is ~0 for unrelated pairs, ~0.5 for diploid full sibs, parent-offspring and haploid
    siblings (two meiotic products of one parent), and 1 for clones.

    For two diploids, conditioning on genotype class also absorbs real signal (siblings share heterozygous
    sites), so the reported relatedness of a diploid pair is instead 2 x the KING-robust within-family
    kinship (Manichaikul et al. 2010): it needs no allele frequencies, is unaffected by population
    structure, and errs low when heterozygous calls drop out. Pairs with a haploid sample use the allele-
    sharing estimate above (KING needs heterozygotes); `method` says which. Both are reported.

    Diploid calls of a haploid sample made haploid by masking its heterozygous calls (as in simulated test
    data) are not haploid draws and are not corrected for. Populations with fewer than `min_pop` samples are
    not assessed."""
    ploidy = ploidy or {}
    X = np.where(G >= 0, G.astype(float) / pmax, np.nan)
    het = (G > 0) & (G < pmax)
    hom = (G == 0) | (G == pmax)
    out, assessed = [], {}
    for p in sorted(set(pops.values())):
        idx = [k for k, s_ in enumerate(names) if pops.get(s_) == p]
        if len(idx) < 2:
            continue
        if len(idx) < min_pop:
            assessed[p] = False
            continue
        assessed[p] = True
        hap = np.array([ploidy.get(names[k], 2) == 1 for k in idx])
        pl = np.where(hap, 1.0, 2.0)[:, None]
        called = np.isfinite(X[idx])
        alt = np.where(called, np.nan_to_num(X[idx]) * pl, 0.0)        # alt chromosomes per sample
        chrom = np.where(called, pl, 0.0)
        A, N = alt.sum(0), chrom.sum(0)
        pos = {k: t for t, k in enumerate(idx)}

        def mu(t, q):
            """Expected allele fraction of sample t given its genotype class at each site (q = alt freq)."""
            x = X[idx[t]]
            if hap[t]:
                return q
            with np.errstate(invalid="ignore", divide="ignore"):
                hom_alt = q * q / (q * q + (1 - q) * (1 - q))
            return np.where((x > 0) & (x < 1), 0.5, hom_alt)
        raw = {}
        for a_, b_ in itertools.combinations(idx, 2):
            ta, tb = pos[a_], pos[b_]
            n_ = N - chrom[ta] - chrom[tb]
            with np.errstate(invalid="ignore", divide="ignore"):
                q = (A - alt[ta] - alt[tb]) / n_
            ok = called[ta] & called[tb] & (n_ >= 2)
            if ok.sum() < min_overlap:
                continue
            ma, mb = mu(ta, q)[ok], mu(tb, q)[ok]
            xa, xb = X[a_][ok], X[b_][ok]
            m = float(np.mean(xa * (1 - xb) + xb * (1 - xa)))
            e = float(np.mean(ma * (1 - mb) + mb * (1 - ma)))
            if e > 0:
                raw[(a_, b_)] = (m, e, int(ok.sum()))
        if not raw:
            continue
        c = float(np.median([m / e for m, e, _ in raw.values()]))
        if c <= 0:
            continue
        selfk = {k: (1.0 if hap[pos[k]] else 0.5) for k in idx}
        for (a_, b_), (m, e, n_sites) in raw.items():
            phi = 1 - (m / e) / c
            r = phi / math.sqrt(selfk[a_] * selfk[b_])
            king = None
            both = (G[a_] >= 0) & (G[b_] >= 0)
            # KING-robust within-family: diploid pairs only (both with heterozygous calls)
            if het[a_][both].any() and het[b_][both].any():
                n_hh = int((het[a_] & het[b_] & both).sum())
                n_opp = int((hom[a_] & hom[b_] & both & (G[a_] != G[b_])).sum())
                n_ha, n_hb = int((het[a_] & both).sum()), int((het[b_] & both).sum())
                if n_ha + n_hb > 0:
                    king = 2 * (n_hh - 2 * n_opp) / (n_ha + n_hb)
            diploid_pair = not hap[pos[a_]] and not hap[pos[b_]] and king is not None
            out.append({"sample_1": names[a_], "sample_2": names[b_], "population": p, "sites": n_sites,
                        "mismatch": m, "expected_mismatch": e, "calibration": c,
                        "relatedness": king if diploid_pair else r,
                        "method": "KING-robust" if diploid_pair else "allele sharing",
                        "relatedness_allele_sharing": r, "relatedness_king": king})
    return out, assessed


def relative_groups(pairs, thr):
    """Union of pairs with relatedness >= thr (per population)."""
    parent = {}

    def find(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for r in pairs:
        if r["relatedness"] >= thr:
            parent[find(r["sample_1"])] = find(r["sample_2"])
    groups = defaultdict(list)
    for x in list(parent):
        groups[find(x)].append(x)
    return [sorted(g) for g in groups.values() if len(g) > 1]


def clone_groups(names, D, thr, miss):
    parent = list(range(len(names)))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    S = len(names)
    for i in range(S):
        for j in range(i + 1, S):
            if np.isfinite(D[i, j]) and D[i, j] <= thr:
                parent[find(i)] = find(j)
    groups = defaultdict(list)
    for i in range(S):
        groups[find(i)].append(i)
    out = []
    for members in groups.values():
        if len(members) > 1:
            rep = min(members, key=lambda k: miss[names[k]])
            out.append((rep, members))
    return out


def pca(G, ncomp=4):
    X = G.astype(float)
    X[X < 0] = np.nan
    mu = np.nanmean(X, axis=0)
    keep = np.isfinite(mu) & (np.nanstd(X, axis=0) > 0)
    X, mu = X[:, keep], mu[keep]
    X = np.where(np.isnan(X), mu, X)
    p = np.clip(mu / max(1, np.nanmax(X)), 1e-3, 1 - 1e-3)
    X = (X - mu) / np.sqrt(p * (1 - p))
    if X.shape[1] < 2 or X.shape[0] < 3:
        return None, None
    U, s, _ = np.linalg.svd(X, full_matrices=False)
    k = min(ncomp, len(s))
    return U[:, :k] * s[:k], (s[:k] ** 2) / (s ** 2).sum()


def save(fig, outdir, name):
    os.makedirs(os.path.join(outdir, "figures"), exist_ok=True)
    fig.savefig(os.path.join(outdir, "figures", name + ".png"), dpi=180, bbox_inches="tight")
    fig.savefig(os.path.join(outdir, "figures", name + ".pdf"), bbox_inches="tight")
    plt.close(fig)


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(labelsize=8, colors=INK)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--popmap", required=True)
    ap.add_argument("--stats", required=True, help="bcftools stats -s - output for --vcf")
    ap.add_argument("--outdir", default="qc")
    ap.add_argument("--outgroup", default=None)
    ap.add_argument("--ploidy", choices=["auto", "1", "2", "haploid", "diploid"], default="auto")
    ap.add_argument("--max-sample-missing", type=float, default=0.5)
    ap.add_argument("--max-sample-missing-old", type=float, default=None,
                    help="missingness cap for specimens collected before --old-year (needs --sample-years); "
                         "default: --max-sample-missing")
    ap.add_argument("--clone-correct", action="store_true")
    ap.add_argument("--clone-threshold", type=float, default=0.005)
    ap.add_argument("--relatedness-threshold", type=float, default=0.35,
                    help="flag sample pairs within a population at or above this relatedness (0.5 = siblings, "
                         "0.25 = half-sibs; 0 = off)")
    ap.add_argument("--remove-relatives", action="store_true",
                    help="keep one sample (least missing data) of each group of related samples")
    ap.add_argument("--mixture", default=None,
                    help="mixture_qc_summary.json (genotype_qc.py): samples flagged there as mixed or contaminated. Their "
                         "relatedness to other samples does not count, and they never represent a group of clones")
    ap.add_argument("--exclude-mixed", action="store_true",
                    help="remove the samples --mixture flags, before clones and relatives are looked for")
    ap.add_argument("--min-overlap", type=int, default=500)
    ap.add_argument("--max-sites", type=int, default=20000)
    ap.add_argument("--min-samples-per-pop", type=int, default=4)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--sample-years", default=None, help="sample,year table")
    ap.add_argument("--old-year", type=int, default=1950, help="specimens collected before this year count as old")
    ap.add_argument("--exclude-before", type=int, default=None,
                    help="remove ingroup specimens collected before this year (unknown years are kept)")
    ap.add_argument("--version", action="version", version=VERSION)
    a = ap.parse_args()
    a.ploidy = {"haploid": "1", "diploid": "2"}.get(a.ploidy, a.ploidy)
    os.makedirs(a.outdir, exist_ok=True)

    pm = read_popmap(a.popmap)
    psc = read_psc(a.stats)
    names, G, pmax, total_sites, tv = load_dosages(a.vcf, a.max_sites, a.ploidy, a.seed, return_tv=True)
    warnings = []

    not_in_popmap = [s for s in names if s not in pm]
    not_in_vcf = [s for s in pm if s not in names]
    if not_in_popmap:
        warnings.append(f"{len(not_in_popmap)} VCF sample(s) not in popmap — excluded: "
                        f"{', '.join(not_in_popmap[:10])}{' …' if len(not_in_popmap) > 10 else ''}")
    if not_in_vcf:
        warnings.append(f"{len(not_in_vcf)} popmap sample(s) absent from VCF: "
                        f"{', '.join(not_in_vcf[:10])}{' …' if len(not_in_vcf) > 10 else ''}")

    rows = {}
    for s in names:
        st = psc.get(s, {})
        called, miss = st.get("called", 0), st.get("missing", 0)
        tot = called + miss
        rows[s] = {
            "sample": s, "population": pm.get(s, "NA"),
            "sites_called": called,
            "missing_frac": round(miss / tot, 4) if tot else 1.0,
            "het_rate": round(st.get("het", 0) / called, 5) if called else float("nan"),
            "ploidy": SAMPLE_PLOIDY.get(s, ""),
            "mean_depth": st.get("mean_depth", float("nan")),
            "clone_group": "", "related_group": "", "nearest_population": "", "status": "keep", "reason": "",
        }
        if s not in pm:
            rows[s]["status"], rows[s]["reason"] = "removed", "not in popmap"
    miss = {s: rows[s]["missing_frac"] for s in names}

    # ploidy sanity check
    ingroup = [s for s in names if s in pm and pm[s] != a.outgroup]
    hets = np.array([rows[s]["het_rate"] for s in ingroup if np.isfinite(rows[s]["het_rate"])
                     and SAMPLE_PLOIDY.get(s, 2) != 1])          # samples given as haploid have no hets
    hap_called = sum(psc.get(s, {}).get("hap", 0) for s in ingroup)
    if a.ploidy != "1" and len(hets) and np.median(hets) < 0.02 and hap_called == 0:
        warnings.append(f"Median heterozygosity is {np.median(hets):.4f} with diploid-coded genotypes: "
                        "these look like haploid genomes called as diploid. Re-run with --ploidy 1, "
                        "otherwise each sample is counted as two chromosomes.")
    if a.ploidy == "1" and len(hets) and np.median(hets) > 0.05:
        warnings.append("--ploidy haploid but median heterozygosity is high before masking — check that "
                        "samples are haploid (tissue with two nuclei or genomes per cell is not).")

    yrs = read_years(a.sample_years) if a.sample_years else {}
    for s in names:
        rows[s]["year"] = "" if yrs.get(s) is None else yrs[s]
    # collection-year filter (sensitivity runs without old specimens)
    if a.sample_years and a.exclude_before:
        n_old = 0
        for s in names:
            y = yrs.get(s)
            if rows[s]["status"] == "keep" and pm.get(s) != a.outgroup and y is not None and y < a.exclude_before:
                rows[s]["status"], rows[s]["reason"] = "removed", f"collected {y} < {a.exclude_before}"
                n_old += 1
        unknown = sum(1 for s in names if yrs.get(s) is None and pm.get(s) not in (None, a.outgroup))
        warnings.append(f"--exclude_before {a.exclude_before}: {n_old} older specimen(s) removed"
                        + (f"; {unknown} specimen(s) with unknown year kept" if unknown else "") + ".")

    # missingness filter; old specimens may have their own, looser cap (--max-sample-missing-old)
    old_cap = a.max_sample_missing_old if a.max_sample_missing_old is not None else a.max_sample_missing
    n_kept_by_old_cap = []
    for s in names:
        y = yrs.get(s)
        is_old = y is not None and y < a.old_year and pm.get(s) != a.outgroup
        cap = old_cap if is_old else a.max_sample_missing
        if rows[s]["status"] == "keep" and miss[s] > cap:
            rows[s]["status"], rows[s]["reason"] = "removed", f"missing {miss[s]:.2f} > {cap}" + (
                " (old-specimen cap)" if is_old and cap != a.max_sample_missing else "")
        elif rows[s]["status"] == "keep" and is_old and miss[s] > a.max_sample_missing:
            n_kept_by_old_cap.append(s)
    if n_kept_by_old_cap:
        warnings.append(f"{len(n_kept_by_old_cap)} specimen(s) collected before {a.old_year} kept under the old-specimen "
                        f"missingness cap ({old_cap}; others: {a.max_sample_missing}): "
                        + ", ".join(f"{s} ({miss[s]:.2f} missing)" for s in n_kept_by_old_cap)
                        + ". They add few genotypes each; the old-specimen sensitivity analysis shows whether "
                          "the results depend on them.")

    # mixed samples go before clones and relatives are looked for: with their false heterozygotes they look related to both
    # individuals in them, and even to others, so a mixed sample could take good ones out of the data set and then go itself
    mixed = set()
    if a.mixture:
        with open(a.mixture) as fh:
            mixed = set(json.load(fh).get("mixed_samples", []))
    if a.exclude_mixed:
        for s in names:
            if s in mixed and rows[s]["status"] == "keep":
                rows[s]["status"], rows[s]["reason"] = "removed", "mixed or contaminated (read counts)"
    # which sample of a clone group stays: one that is not mixed, then the one with the least missing data
    worse = {s: miss[s] + (s in mixed) for s in names}

    idx = {s: i for i, s in enumerate(names)}
    cand = [s for s in names if rows[s]["status"] == "keep" and pm.get(s) != a.outgroup]
    ci = [idx[s] for s in cand]
    Gc = G[ci]
    D, Nov = pairwise_distance(Gc, pmax, a.min_overlap)

    # Clone distances on transversions: postmortem damage (C>T/G>A) adds spurious differences only at
    # transitions, which would push damaged clones above the threshold. Needs real bases and enough sites.
    clone_basis = "all SNPs"
    Dcl = D
    if tv.sum() >= 2000:
        Dcl, _ = pairwise_distance(Gc[:, tv], pmax, a.min_overlap)
        clone_basis = "transversions (robust to DNA damage)"
    # Low-coverage specimens may share too few sites in the random subset: recompute those pairs
    # on every site before giving up, and name any that stay unresolved.
    unresolved = [(i, j) for i in range(len(cand)) for j in range(i + 1, len(cand)) if not np.isfinite(Dcl[i, j])]
    if unresolved and total_sites > G.shape[1]:
        _, Gfull, _, _, tvf = load_dosages(a.vcf, total_sites + 1, a.ploidy, a.seed, return_tv=True)
        Gf = Gfull[ci][:, tvf] if clone_basis.startswith("transversions") else Gfull[ci]
        for i, j in unresolved:
            both = (Gf[i] >= 0) & (Gf[j] >= 0)
            if both.sum() >= a.min_overlap:
                d = np.abs(Gf[i][both].astype(float) - Gf[j][both]).sum() / both.sum() / pmax
                Dcl[i, j] = Dcl[j, i] = d
        unresolved = [(i, j) for i, j in unresolved if not np.isfinite(Dcl[i, j])]
    if unresolved:
        involved = sorted({cand[k] for p_ in unresolved for k in p_})
        warnings.append(f"Clone status unresolved for {len(unresolved)} pair(s) with < {a.min_overlap} shared "
                        f"sites even using all SNPs (low-coverage specimens): {', '.join(involved[:10])}"
                        + (" …" if len(involved) > 10 else "") + ". These cannot be checked for clonality.")

    # clone correction
    clone_rows = []
    if a.clone_correct and len(cand) > 1:
        for gnum, (rep, members) in enumerate(clone_groups(cand, Dcl, a.clone_threshold, worse), 1):
            gid = f"MLG{gnum:03d}"
            pops = sorted({pm[cand[k]] for k in members})
            if len(pops) > 1:
                warnings.append(f"{gid} spans populations {', '.join(pops)} (clone shared across sites, "
                                "or a sample mix-up)")
            for k in members:
                s = cand[k]
                rows[s]["clone_group"] = gid
                clone_rows.append({"group": gid, "sample": s, "population": pm[s],
                                   "representative": cand[rep], "missing_frac": miss[s]})
                if k != rep:
                    rows[s]["status"], rows[s]["reason"] = "removed", f"clone of {cand[rep]} ({gid})"

    # relatedness among the samples left after clone correction: siblings (e.g. offspring of one
    # mother) pass the clone threshold but share half their genome, which inflates drift in the SFS
    rel_pairs, rel_groups, rel_assessed = [], [], {}
    if a.relatedness_threshold and a.relatedness_threshold > 0:
        kept = [k for k, s_ in enumerate(cand) if rows[s_]["status"] == "keep"]
        Gr = Gc[:, tv] if clone_basis.startswith("transversions") else Gc
        rel_pairs, rel_assessed = relatedness([cand[k] for k in kept], Gr[kept], pmax,
                                              {cand[k]: pm[cand[k]] for k in kept}, a.min_overlap,
                                              ploidy={cand[k]: SAMPLE_PLOIDY.get(cand[k], 2) for k in kept})
        # a mixed sample that stays (no --exclude-mixed) is no evidence that others are related to it
        suspect = sorted({s_ for r in rel_pairs if r["relatedness"] >= a.relatedness_threshold
                          for s_ in (r["sample_1"], r["sample_2"]) if s_ in mixed})
        for r in rel_pairs:
            r["related"] = r["relatedness"] >= a.relatedness_threshold and not mixed & {r["sample_1"], r["sample_2"]}
        if suspect:
            warnings.append(f"{', '.join(suspect)}: flagged as mixed or contaminated, so their likeness to other samples is not "
                            "counted as relatedness (false heterozygotes make unrelated samples look related).")
        rel_groups = relative_groups([r for r in rel_pairs if r["related"]], a.relatedness_threshold)
        for g in rel_groups:
            rmax = max(r["relatedness"] for r in rel_pairs if r["sample_1"] in g and r["sample_2"] in g)
            rep_ = min(g, key=lambda x: miss[x])
            for s_ in g:
                rows[s_]["related_group"] = ",".join(t for t in g if t != s_)
                if a.remove_relatives and s_ != rep_:
                    rows[s_]["status"], rows[s_]["reason"] = "removed", f"related to {rep_} (r up to {rmax:.2f})"
            warnings.append(
                f"Related samples in {pm[g[0]]}: {', '.join(g)} (relatedness up to {rmax:.2f}; ~0.5 = siblings, "
                "or parent and offspring). Relatives share alleles "
                "beyond what drift explains, which inflates drift in the SFS and can mimic a bottleneck. "
                + (f"Kept {rep_} (least missing data)." if a.remove_relatives else
                   "Rerun with --remove_relatives to keep one of them, or check the result without them."))
        skipped = sorted(p for p, ok in rel_assessed.items() if not ok)
        if skipped:
            warnings.append(f"Relatedness not assessed in {', '.join(skipped)} (fewer than 4 samples: no "
                            "baseline of unrelated pairs).")

    # mislabel check: mean distance to own pop vs nearest other pop
    pops_c = sorted({pm[s] for s in cand})
    for i, s in enumerate(cand):
        means = {}
        for p in pops_c:
            js = [j for j, t in enumerate(cand) if pm[t] == p and j != i and rows[t]["status"] == "keep"]
            v = D[i, js] if js else np.array([])
            v = v[np.isfinite(v)]
            if len(v):
                means[p] = float(v.mean())
        if means:
            near = min(means, key=means.get)
            rows[s]["nearest_population"] = near
            own = means.get(pm[s])
            if near != pm[s] and own is not None and means[near] < 0.9 * own:
                warnings.append(f"{s} (labelled {pm[s]}) is genetically closer to {near} "
                                f"({means[near]:.3f} vs {own:.3f}) — check the label")

    keep = [s for s in names if rows[s]["status"] == "keep"]
    ing_keep = [s for s in keep if pm.get(s) != a.outgroup]
    # old specimens lost to the QC filters: they carry the temporal signal, so say so prominently
    old = [s for s in names if pm.get(s) not in (None, a.outgroup) and yrs.get(s) is not None and yrs[s] < a.old_year]
    old_removed = [s for s in old if rows[s]["status"] == "removed" and not rows[s]["reason"].startswith("collected")]
    if old_removed:
        warnings.append(f"{len(old_removed)} of {len(old)} specimen(s) collected before {a.old_year} removed by the "
                        "sample QC: " + ", ".join(f"{s} ({rows[s]['reason']})" for s in old_removed[:8])
                        + ("…" if len(old_removed) > 8 else "")
                        + ". Old specimens carry the temporal signal; for missingness, consider a looser cap for old "
                          "specimens only (--max_sample_missing_old) or more sequencing of these samples.")

    counts = defaultdict(int)
    for s in ing_keep:
        counts[pm[s]] += 1
    small = {p: n for p, n in counts.items() if n < a.min_samples_per_pop}
    if small:
        warnings.append("Populations with fewer than "
                        f"{a.min_samples_per_pop} retained samples (SFS will be weak): "
                        + ", ".join(f"{p} ({n})" for p, n in small.items()))
    lost = sorted({pm[s] for s in names if s in pm and pm[s] != a.outgroup} - set(counts))
    if lost:
        warnings.append(f"Populations with NO retained samples: {', '.join(lost)}")

    # ---------------- outputs ----------------
    cols = ["sample", "population", "year", "status", "reason", "sites_called", "missing_frac", "het_rate", "ploidy",
            "related_group",
            "mean_depth", "clone_group", "nearest_population"]
    with open(os.path.join(a.outdir, "sample_qc.tsv"), "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for s in names:
            fh.write("\t".join(str(rows[s][c]) for c in cols) + "\n")
    with open(os.path.join(a.outdir, "keep_samples.txt"), "w") as fh:
        fh.writelines(s + "\n" for s in keep)
    with open(os.path.join(a.outdir, "popmap.qc.txt"), "w") as fh:
        fh.writelines(f"{s}\t{pm[s]}\n" for s in keep)
    with open(os.path.join(a.outdir, "relatedness.tsv"), "w") as fh:
        rc = ["population", "sample_1", "sample_2", "sites", "relatedness", "method", "related",
              "relatedness_allele_sharing", "relatedness_king", "mismatch", "expected_mismatch", "calibration"]
        fh.write("\t".join(rc) + "\n")
        for r in sorted(rel_pairs, key=lambda r: (r["population"], -r["relatedness"])):
            fh.write("\t".join("" if r[c] is None else (f"{r[c]:.4g}" if isinstance(r[c], float) else str(r[c]))
                               for c in rc) + "\n")
    with open(os.path.join(a.outdir, "clone_groups.tsv"), "w") as fh:
        fh.write("group\tsample\tpopulation\trepresentative\tmissing_frac\n")
        for r in clone_rows:
            fh.write("\t".join(str(r[k]) for k in ("group", "sample", "population", "representative", "missing_frac")) + "\n")

    # figures
    pops_all = sorted({rows[s]["population"] for s in names})
    cmap = plt.get_cmap("tab20" if len(pops_all) > 10 else "tab10")
    pcol = {p: cmap(i % cmap.N) for i, p in enumerate(pops_all)}

    order = sorted(names, key=lambda s: (rows[s]["population"], s))
    fig, axes = plt.subplots(2, 1, figsize=(max(6, 0.12 * len(order) + 2), 5.5), sharex=True)
    x = np.arange(len(order))
    for ax, key, lab, thr in ((axes[0], "missing_frac", "Missing fraction", a.max_sample_missing),
                              (axes[1], "het_rate", "Heterozygous / called", None)):
        vals = [rows[s][key] for s in order]
        cols_ = [pcol[rows[s]["population"]] if rows[s]["status"] == "keep" else "#d9dde2" for s in order]
        ax.bar(x, vals, color=cols_, width=0.85)
        if thr is not None:
            ax.axhline(thr, color=ACCENT, lw=1, ls="--")
        ax.set_ylabel(lab, fontsize=8)
        style(ax)
    axes[1].set_xticks(x, order, rotation=90, fontsize=5 if len(order) > 60 else 7)
    axes[0].set_title("Per-sample QC (grey = removed)", fontsize=10)
    save(fig, a.outdir, "sample_qc")

    fin = Dcl[np.triu_indices_from(Dcl, 1)]
    fin = fin[np.isfinite(fin)]
    if len(fin):
        fig, ax = plt.subplots(figsize=(6, 3.5))
        ax.hist(fin, bins=80, color=MUTED)
        ax.axvline(a.clone_threshold, color=ACCENT, lw=1.2, ls="--", label=f"clone threshold {a.clone_threshold}")
        ax.set_xlabel("Pairwise genetic distance (proportion of allele differences)")
        ax.set_ylabel("Sample pairs")
        ax.set_yscale("log")
        ax.legend(fontsize=8, frameon=False)
        ax.set_title("Clone detection — pairs left of the line are collapsed", fontsize=10)
        style(ax)
        save(fig, a.outdir, "pairwise_distance")

    pk = [i for i, s in enumerate(cand) if rows[s]["status"] == "keep"]
    pcs, var = pca(Gc[pk]) if len(pk) >= 3 else (None, None)
    if pcs is not None:
        with open(os.path.join(a.outdir, "pca.tsv"), "w") as fh:
            fh.write("sample\tpopulation\t" + "\t".join(f"PC{k+1}" for k in range(pcs.shape[1])) + "\n")
            for r, i in enumerate(pk):
                fh.write(f"{cand[i]}\t{pm[cand[i]]}\t" + "\t".join(f"{v:.5f}" for v in pcs[r]) + "\n")
        fig, ax = plt.subplots(figsize=(6.2, 5))
        for p in sorted({pm[cand[i]] for i in pk}):
            r = [k for k, i in enumerate(pk) if pm[cand[i]] == p]
            ax.scatter(pcs[r, 0], pcs[r, 1], s=28, color=pcol[p], label=p, edgecolors="white", linewidths=0.5)
        ax.set_xlabel(f"PC1 ({var[0]*100:.1f}%)")
        ax.set_ylabel(f"PC2 ({var[1]*100:.1f}%)" if len(var) > 1 else "PC2")
        ax.legend(fontsize=7, frameon=False, bbox_to_anchor=(1.02, 1), loc="upper left")
        ax.set_title("PCA of retained ingroup samples", fontsize=10)
        style(ax)
        save(fig, a.outdir, "pca")

    status_counts = defaultdict(int)
    for s in names:
        status_counts[rows[s]["reason"].split(" ")[0] if rows[s]["status"] == "removed" else "kept"] += 1
    summary = {
        "version": VERSION, "samples_in_vcf": len(names), "samples_kept": len(keep),
        "removed_not_in_popmap": len(not_in_popmap),
        "removed_missingness": sum(1 for s in names if rows[s]["reason"].startswith("missing")),
        "removed_clones": sum(1 for s in names if rows[s]["reason"].startswith("clone")),
        "removed_mixed": sum(1 for s in names if rows[s]["reason"].startswith("mixed")),
        "removed_collection_year": sum(1 for s in names if rows[s]["reason"].startswith("collected")),
        "old_specimens": len(old), "old_year": a.old_year,
        "old_removed": [{"sample": s, "year": yrs[s], "reason": rows[s]["reason"]} for s in old_removed],
        "clone_groups": len({r['group'] for r in clone_rows}),
        "samples_per_population_kept": dict(sorted(counts.items())),
        "sites_after_site_filters": total_sites, "sites_used_for_distance_pca": int(G.shape[1]),
        "ploidy": a.ploidy, "clone_threshold": a.clone_threshold if a.clone_correct else None,
        "clone_distance_basis": clone_basis, "clone_pairs_unresolved": len(unresolved),
        "relatedness_threshold": a.relatedness_threshold,
        "related_groups": [{"samples": g, "population": pm[g[0]],
                            "max_relatedness": max(r["relatedness"] for r in rel_pairs
                                                   if r["sample_1"] in g and r["sample_2"] in g)} for g in rel_groups],
        "relatives_removed": bool(a.remove_relatives),
        "relatedness_not_assessed": sorted(p for p, ok in rel_assessed.items() if not ok),
        "warnings": warnings,
    }
    with open(os.path.join(a.outdir, "qc_summary.json"), "w") as fh:
        json.dump(summary, fh, indent=2)
    print(json.dumps(summary, indent=2))
    if not ing_keep:
        sys.exit("No ingroup samples passed QC")


if __name__ == "__main__":
    main()
