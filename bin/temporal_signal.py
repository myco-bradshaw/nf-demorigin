#!/usr/bin/env python3
"""temporal_signal.py — the substitution rate per site per year from specimens collected in different years.

A specimen collected later has had more time to accumulate mutations since the population's common ancestor
with the outgroup: with a molecular clock, the share of derived alleles a specimen carries rises with its
collection year, and the slope is the substitution rate per year (root-to-tip regression; Rambaut et al.
2016, TempEst). This rate per year is what dating needs: split times in generations (GADMA, with its
mutation rate) become years as t x mu_GADMA / rate, with no generation time.

  * per specimen: derived alleles (per chromosome) at transversion SNPs, over the transversion SNPs it is
    called at. Transversions only: post-mortem damage (C->T, G->A) adds false derived alleles to old specimens.
  * polarised by the outgroup (all called outgroup chromosomes agree) or INFO/AA, as the psi step does.
  * slope by least squares on collection year; 95% interval from a block bootstrap over genomic blocks.
  * date-randomisation tests: years shuffled among specimens (all), and within populations (so that a
    population difference that happens to line up with collection years cannot make a slope).
  * rate per site per year = slope x polarised SNPs / (callable bp x share of them with the ancestral state
    known). Mutations on the specimens' branches fall where the outgroup is monomorphic, so they are polarisable;
    the callable length is cut to the sites where polarisation was possible (the outgroup called, or INFO/AA),
    estimated from the SNPs. All SNPs counted pass the rules that define the callable length (--pop-call-rate in
    every ingroup population, --max-missing over all samples); --snp-survival undoes site-quality filters that
    drop SNPs but no invariant sites.

Usable as a clock when the slope is positive, its bootstrap interval excludes 0, and both randomisation
tests give p < 0.05. Otherwise the upper end of the interval still bounds the rate: a rate range whose fast
end lies above it is inconsistent with the specimens. Outputs <out>.json and <out>_samples.tsv.
"""
import argparse
import gzip
import json
import math
import sys

import numpy as np

sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.realpath(__file__)))
from demorigin_version import VERSION  # noqa: E402

TRANSITIONS = {frozenset("AG"), frozenset("CT")}


def open_any(p):
    return gzip.open(p, "rt") if str(p).endswith((".gz", ".bgz")) else open(p)


def read_popmap(p):
    pm = {}
    for line in open(p):
        f = line.split()
        if len(f) >= 2 and not line.startswith("#"):
            pm[f[0]] = f[1]
    return pm


def read_years(p):
    yrs = {}
    for line in open(p):
        f = [x.strip() for x in line.replace("\t", ",").split(",")]
        if len(f) < 2 or f[0].lower() == "sample":
            continue
        try:
            yrs[f[0]] = float(f[1])
        except ValueError:
            pass
    return yrs


def load(vcf, pm, outgroup, ancestral, haploid, block_bp, pop_call_rate=0.0, max_missing=None,
         old=frozenset(), old_min_dp=None):
    """Per specimen and genomic block: derived allele dosage, called sites, and read depth (sum and number of
    genotypes with a depth) at transversion SNPs.

    Sites must pass the callable-length rules: in each ingroup population at least ceil(pop_call_rate x n)
    samples called, and over all popmap samples (outgroup included) at most max_missing missing. Genotypes of
    specimens in `old` with depth below old_min_dp (or no depth) are left out of the derived share."""
    samples = idx = out_idx = None
    blocks = {}
    D, C, R, N = [], [], [], []     # per block: arrays over specimens
    masked = None
    n_pol, n_tv, n_snp, n_rule_fail, n_anc = 0, 0, 0, 0, 0
    rule = None
    with open_any(vcf) as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                names = line.rstrip("\n").split("\t")[9:]
                samples = [s for s in names if pm.get(s) not in (None, outgroup)]
                idx = [names.index(s) for s in samples]
                masked = np.zeros(len(samples), int)
                is_old = [s in old for s in samples]
                out_idx = [i for i, s in enumerate(names) if pm.get(s) == outgroup]
                if ancestral == "outgroup" and not out_idx:
                    sys.exit(f"no samples of the outgroup population {outgroup!r} in the VCF")
                all_idx = [i for i, s in enumerate(names) if s in pm]
                groups = {}
                for i, s in enumerate(names):
                    if s in pm and pm[s] != outgroup:
                        groups.setdefault(pm[s], []).append(i)
                need = {p: max(1, math.ceil(pop_call_rate * len(ix) - 1e-9)) for p, ix in groups.items()}
                need_all = math.ceil((1 - max_missing) * len(all_idx) - 1e-9) if max_missing is not None else 0
                rule = (groups, need, all_idx, need_all)
                continue
            f = line.rstrip("\n").split("\t")
            ref, alt = f[3].upper(), f[4].upper()
            if len(ref) != 1 or len(alt) != 1 or alt in (".", "*"):
                continue
            fmt = f[8].split(":")
            try:
                gti = fmt.index("GT")
            except ValueError:
                continue
            dpi = fmt.index("DP") if "DP" in fmt else None
            adi = fmt.index("AD") if "AD" in fmt else None
            gts = f[9:]

            def alleles(i):
                return gts[i].split(":")[gti].replace("|", "/").split("/")

            def called(i):
                return any(x not in (".", "") for x in alleles(i))
            groups, need, all_idx, need_all = rule
            if sum(called(i) for i in all_idx) < need_all or \
                    any(sum(called(i) for i in ix) < need[p] for p, ix in groups.items()):
                n_rule_fail += 1
                continue
            n_snp += 1
            if ancestral == "outgroup":
                a = c = 0
                for i in out_idx:
                    for al in alleles(i):
                        if al in ("0", "1"):
                            c += 1
                            a += al == "1"
                if c == 0:
                    continue
                n_anc += 1                  # the outgroup is called: the site could have been polarised
                if 0 < a < c:
                    continue
                flip = a == c
            else:
                info = dict(kv.split("=", 1) for kv in f[7].split(";") if "=" in kv)
                aa = info.get("AA", ".").upper()
                if aa in ("", ".", "N", "-"):
                    continue
                n_anc += 1
                if aa not in (ref, alt):
                    continue
                flip = aa == alt
            n_pol += 1
            if frozenset(ref + alt) in TRANSITIONS:
                continue
            n_tv += 1
            key = (f[0], int(f[1]) // block_bp)
            b = blocks.get(key)
            if b is None:
                b = blocks[key] = len(D)
                for arr in (D, C, R, N):
                    arr.append(np.zeros(len(samples)))
            for k, i in enumerate(idx):
                als = [x for x in alleles(i) if x in ("0", "1")]
                if not als:
                    continue
                dp = depth(gts[i], dpi, adi)
                if is_old[k] and old_min_dp and (dp is None or dp < old_min_dp):
                    masked[k] += 1
                    continue
                if dp is not None:
                    R[b][k] += dp
                    N[b][k] += 1
                if samples[k] in haploid:
                    if len(set(als)) != 1:
                        continue          # a heterozygous call in a haploid specimen: missing
                    als = als[:1]
                der = sum(1 for x in als if x == ("0" if flip else "1"))
                D[b][k] += der / len(als)
                C[b][k] += 1
    if samples is None:
        sys.exit("VCF has no #CHROM line")
    return samples, np.array(D), np.array(C), np.array(R), np.array(N), masked, {
                                               "polarised_snps": n_pol, "transversion_snps": n_tv,
                                               "snps_passing_callable_rules": n_snp,
                                               "snps_with_ancestral_state_called": n_anc,
                                               "snps_failing_callable_rules": n_rule_fail}


def depth(gt_field, dpi, adi):
    """Read depth of one genotype: FORMAT/DP, else the sum of FORMAT/AD; None when neither is there."""
    f = gt_field.split(":")
    if dpi is not None and dpi < len(f) and f[dpi] not in (".", ""):
        try:
            return float(f[dpi])
        except ValueError:
            pass
    if adi is not None and adi < len(f) and f[adi] not in (".", ""):
        try:
            return float(sum(int(v) for v in f[adi].split(",") if v not in (".", "")))
        except ValueError:
            pass
    return None


def year_depth_fit(x, y, logd):
    """Least squares of derived share on collection year and log mean depth: (year slope, depth slope)."""
    X = np.column_stack([np.ones_like(x), x - x.mean(), logd - logd.mean()])
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    return float(beta[1]), float(beta[2])


def slope(x, y):
    xm = x - x.mean()
    return float((xm * (y - y.mean())).sum() / (xm ** 2).sum())


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--popmap", required=True)
    ap.add_argument("--years", required=True, help="sample,year")
    ap.add_argument("--outgroup", default=None)
    ap.add_argument("--ancestral", choices=["outgroup", "aa"], default="outgroup")
    ap.add_argument("--haploid", default=None, help="file of haploid sample names")
    ap.add_argument("--callable-bp", type=float, default=None,
                    help="callable bp of the genome (variant and invariant); without it no rate per site")
    ap.add_argument("--pop-call-rate", type=float, default=0.0,
                    help="as CALLABLE_SITES: share of each ingroup population that must be called at a SNP")
    ap.add_argument("--max-missing", type=float, default=None,
                    help="as CALLABLE_SITES: largest share of all popmap samples (outgroup included) missing at a SNP")
    ap.add_argument("--snp-survival", type=float, default=1.0,
                    help="share of SNPs kept by site-quality filters that drop no invariant sites; SNPs are divided by it")
    ap.add_argument("--perm-popmap", default=None,
                    help="populations for the within-population date randomisation (default: --popmap), e.g. refined")
    ap.add_argument("--old-year", type=float, default=None,
                    help="specimens collected before this year are 'old' (for --old-min-depth)")
    ap.add_argument("--old-min-depth", type=float, default=None,
                    help="old specimens' genotypes below this read depth (FORMAT/DP or summed AD) are left out")
    ap.add_argument("--rate-range", default=None,
                    help="'lo,hi' substitution rate per site per year to test against (mutation rate / generation time)")
    ap.add_argument("--block-bp", type=int, default=1000000)
    ap.add_argument("--bootstrap", type=int, default=1000)
    ap.add_argument("--permutations", type=int, default=2000)
    ap.add_argument("--min-span", type=float, default=20.0, help="years between oldest and newest specimen needed")
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--out", required=True)
    ap.add_argument("--version", action="version", version=VERSION)
    a = ap.parse_args()

    pm = read_popmap(a.popmap)
    yrs = read_years(a.years)
    haploid = set(open(a.haploid).read().split()) if a.haploid else set()
    old = frozenset(k for k, y_ in yrs.items() if a.old_year is not None and y_ < a.old_year)
    samples, D, C, R, N, masked, counts = load(a.vcf, pm, a.outgroup, a.ancestral, haploid, a.block_bp,
                                               a.pop_call_rate, a.max_missing, old, a.old_min_depth)
    res = {"version": VERSION, "method": "root-to-tip regression of derived-allele share (transversions) on "
           "collection year; block bootstrap and date randomisation", "ancestral": a.ancestral,
           **counts, "snp_survival": a.snp_survival, "callable_rules": {"pop_call_rate": a.pop_call_rate,
                                                                        "max_missing": a.max_missing},
           "blocks": int(len(D))}
    # Mutations on the specimens' branches fall at sites where the outgroup is monomorphic, so they are counted by
    # the polarised SNPs. The callable length is cut to the share of sites where the ancestral state is known (the
    # outgroup called, or INFO/AA), estimated from the SNPs that pass the callable rules.
    f_anc = (counts["snps_with_ancestral_state_called"] / counts["snps_passing_callable_rules"]
             if counts["snps_passing_callable_rules"] else 1.0)
    res["ancestral_callable_fraction"] = f_anc
    n_snp = counts["polarised_snps"] / (a.snp_survival or 1.0)
    L_eff = a.callable_bp * f_anc if a.callable_bp else None
    keep = [k for k, s in enumerate(samples) if s in yrs and C[:, k].sum() > 0] if len(D) else []
    rows = []
    for k, s in enumerate(samples):
        c = float(C[:, k].sum()) if len(D) else 0.0
        nd = float(N[:, k].sum()) if len(D) else 0.0
        rows.append({"sample": s, "population": pm.get(s, ""), "year": yrs.get(s, ""),
                     "transversion_sites_called": int(c),
                     "derived_share": float(D[:, k].sum() / c) if c else float("nan"),
                     "mean_depth": float(R[:, k].sum() / nd) if nd else float("nan"),
                     "old": s in old, "genotypes_masked_low_depth": int(masked[k]) if masked is not None else 0,
                     "used": k in keep})
    res["old_specimens"] = {"before_year": a.old_year, "min_depth": a.old_min_depth,
                            "genotypes_masked": int(masked.sum()) if masked is not None else 0}
    x = np.array([yrs[samples[k]] for k in keep], float)
    span = float(x.max() - x.min()) if len(x) else 0.0
    res.update(n_specimens=len(keep), year_span=span, oldest_year=float(x.min()) if len(x) else None,
               newest_year=float(x.max()) if len(x) else None)
    if len(keep) < 3 or span < a.min_span or len(D) < 2:
        res.update(usable=False, verdict=f"not tested: {len(keep)} dated specimens over {span:.0f} years "
                   f"(need >= 3 over >= {a.min_span:g}) and {len(D)} genomic blocks")
        return write(a, res, rows)
    Dk, Ck, Rk, Nk = D[:, keep], C[:, keep], R[:, keep], N[:, keep]
    y = Dk.sum(0) / Ck.sum(0)
    b0 = slope(x, y)
    # depth: does the derived share follow read depth rather than (or as well as) collection year?
    has_depth = bool((Nk.sum(0) > 0).all())
    if has_depth:
        logd = np.log(Rk.sum(0) / Nk.sum(0))
        dep_ok = np.ptp(logd) > 0
        adj0 = year_depth_fit(x, y, logd) if dep_ok else None
    else:
        dep_ok, adj0 = False, None
    rng = np.random.default_rng(a.seed)
    boots, adj_boots = [], []
    nb = len(D)
    for _ in range(a.bootstrap):
        ib = rng.integers(0, nb, nb)
        cc = Ck[ib].sum(0)
        if (cc == 0).any():
            continue
        yb = Dk[ib].sum(0) / cc
        boots.append(slope(x, yb))
        if adj0 is not None:
            nn = Nk[ib].sum(0)
            if (nn > 0).all():
                adj_boots.append(year_depth_fit(x, yb, np.log(Rk[ib].sum(0) / nn)))
    boots = np.array(boots)
    lo, hi = (float(v) for v in np.percentile(boots, [2.5, 97.5]))
    # date randomisation: all specimens, and within populations
    ppm = read_popmap(a.perm_popmap) if a.perm_popmap else pm
    pops = np.array([ppm.get(samples[k], "") for k in keep])
    res["randomisation_populations"] = "refined" if a.perm_popmap else "popmap"
    perm_all = np.array([slope(rng.permutation(x), y) for _ in range(a.permutations)])
    p_all = float((1 + np.sum(perm_all >= b0)) / (1 + a.permutations))
    grouped = [np.where(pops == p)[0] for p in np.unique(pops)]
    varying = [g for g in grouped if len(g) >= 2 and np.ptp(x[g]) > 0]
    p_within = None
    if varying:
        perm_w = []
        for _ in range(a.permutations):
            xp = x.copy()
            for g in grouped:
                xp[g] = rng.permutation(x[g])
            perm_w.append(slope(xp, y))
        p_within = float((1 + np.sum(np.array(perm_w) >= b0)) / (1 + a.permutations))
    res.update(slope_per_year=b0, slope_ci95=[lo, hi], p_date_randomisation=p_all,
               p_date_randomisation_within_populations=p_within,
               r_year_vs_derived=float(np.corrcoef(x, y)[0, 1]))
    if b0 < 0 and hi < 0:
        res["warning"] = ("older specimens carry MORE derived alleles than younger ones: an artefact (damage beyond "
                          "transversions, contamination, genotyping error at low depth, or reference bias), not a clock")
    # depth check
    dc = {"checked": adj0 is not None}
    if adj0 is None:
        dc["reason"] = ("no read depth (FORMAT/DP or AD) in the VCF" if not has_depth
                        else "every specimen has the same mean depth")
        depth_explains = False
    else:
        ab = np.array(adj_boots)
        ylo, yhi = (float(v) for v in np.percentile(ab[:, 0], [2.5, 97.5]))
        dlo, dhi = (float(v) for v in np.percentile(ab[:, 1], [2.5, 97.5]))
        depth_effect = dlo > 0 or dhi < 0
        depth_explains = bool(depth_effect and lo > 0 and not ylo > 0)
        dc.update(r_year_vs_log_depth=float(np.corrcoef(x, logd)[0, 1]),
                  slope_per_year_depth_adjusted=adj0[0], slope_depth_adjusted_ci95=[ylo, yhi],
                  derived_share_per_log_depth=adj0[1], derived_share_per_log_depth_ci95=[dlo, dhi],
                  depth_effect=bool(depth_effect))
        dc["verdict"] = ("the slope on year goes away once read depth is allowed for: depth, not time, explains it"
                         if depth_explains else
                         "derived share changes with read depth, but the slope on year remains with depth allowed for"
                         if depth_effect and lo > 0 else
                         "derived share changes with read depth (the slope on year is not significant either way)"
                         if depth_effect else "no effect of read depth on the derived share")
        if abs(dc["r_year_vs_log_depth"]) > 0.8:
            dc["note"] = ("collection year and depth are strongly correlated (|r| > 0.8): their effects can hardly be "
                          "told apart; --temporal_old_min_depth tests whether the slope survives on well-covered genotypes")
    res["depth_check"] = dc
    # rate per site per year
    if a.callable_bp:
        scale = n_snp / L_eff                   # polarised SNPs per callable bp with the ancestral state known
        res["rate_per_site_per_year"] = b0 * scale
        res["rate_ci95"] = [lo * scale, hi * scale]
        res["rate_upper_bound"] = max(0.0, hi * scale)
        res["rate_bootstrap_draws"] = [float(v) for v in (boots * scale)[:1000]]
    usable = bool(b0 > 0 and lo > 0 and p_all < 0.05 and (p_within is None or p_within < 0.05)
                  and a.callable_bp and not depth_explains)
    res["usable"] = usable
    why = []
    if not b0 > 0:
        why.append("the slope is not positive")
    if not lo > 0:
        why.append("its 95% interval includes 0")
    if not p_all < 0.05:
        why.append(f"date randomisation p = {p_all:.2f}")
    if p_within is not None and not p_within < 0.05:
        why.append(f"within-population randomisation p = {p_within:.2f}")
    if not a.callable_bp:
        why.append("no callable length to turn the slope into a rate per site")
    if depth_explains:
        why.append("the slope goes away once read depth is allowed for")
    res["verdict"] = ("a clock: the specimens' collection years date the substitutions" if usable else
                      "no usable clock (" + "; ".join(why) + ")")
    if a.rate_range and a.callable_bp:
        rlo, rhi = (float(v) for v in a.rate_range.split(","))
        ub, lb = res["rate_ci95"][1], res["rate_ci95"][0]
        res["rate_range_tested"] = [rlo, rhi]
        res["fast_end_ruled_out"] = bool(ub < rhi)
        res["slow_end_ruled_out"] = bool(usable and lb > rlo)
        res["range_note"] = (
            (f"rates above {max(ub, 0):.3g} per site per year (the bootstrap upper bound) are inconsistent with the "
             f"specimens, so the fast end of {rlo:.3g}-{rhi:.3g} is ruled out" if ub < rhi else
             f"the specimens do not rule out the fast end of {rlo:.3g}-{rhi:.3g} (upper bound {ub:.3g})")
            + (f"; the slow end is ruled out too (lower bound {lb:.3g})" if res["slow_end_ruled_out"] else ""))
    return write(a, res, rows)


def write(a, res, rows):
    with open(a.out + ".json", "w") as fh:
        json.dump(res, fh, indent=2)
    cols = ["sample", "population", "year", "transversion_sites_called", "derived_share", "mean_depth", "old",
            "genotypes_masked_low_depth", "used"]
    with open(a.out + "_samples.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(f"{r[c]:.6g}" if isinstance(r[c], float) and not math.isnan(r[c]) else str(r[c])
                               for c in cols) + "\n")
    print(json.dumps({k: res.get(k) for k in ("n_specimens", "year_span", "slope_per_year", "rate_per_site_per_year",
                                              "usable", "verdict")}))


if __name__ == "__main__":
    main()
