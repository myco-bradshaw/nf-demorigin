#!/usr/bin/env python3
"""Genotype-level QC from allele depths: mixtures/contamination, reference bias, diversity per bp.

1. Allele balance (mixture / contamination). In a clean diploid sample, reads at a true
   heterozygote split ~Binomial(n, 0.5). DNA from a second individual (several specimens in one
   packet or tube, cross-contamination) adds calls whose minor allele carries a small share of reads. For each
   sample, the hets with depth >= --ab-min-depth whose minor allele is < --skew-fraction of the reads are
   counted and their binomial expectation at the same depths subtracted. The excess is expressed per
   callable bp (per called SNP without callable sites): genotyping errors give a roughly constant rate per
   bp, whereas the *share* of lopsided hets also grows when a sample simply has few true hets (low
   diversity), which would flag clean samples of bottlenecked populations. A sample is flagged when its
   excess per bp is a robust outlier in the cohort (> median + 4 x scaled MAD) and its lopsided share
   exceeds the expectation by at least --ab-max-excess.

2. Reference bias. Reads carrying non-reference alleles map less well, the more so the more divergent
   the sample and the shorter the reads. Symptoms that should not depend on biology:
     * the reference-allele share at heterozygotes rises above 0.5,
     * missingness rises,
     * the mapping rate falls,
   in step with the sample's divergence from the reference (alt alleles per callable bp, or per called
   SNP without callable sites). Spearman correlations across ingroup samples (old specimens excluded
   when --years is given, as they differ in missingness for other reasons) with permutation p-values.
   If such a trend is significant, diversity of the populations far from the reference is
   underestimated, which pulls the diversity cline and psi toward the reference's own population.

3. Diversity per callable bp (with --callable): per-population nucleotide diversity pi summed over SNPs
   and divided by the population's callable bp, which counts invariant sites, unlike per-SNP measures.

Writes {out}_samples.tsv, {out}_populations.tsv, {out}_summary.json, {out}.png.
"""
import argparse
import csv
import json
import math
import random
import sys

from demorigin_version import VERSION  # noqa: E402
from demorigin_io import open_any, read_popmap, read_years  # noqa: E402


_SKEW = {}


def p_skew(n, frac):
    """P(minor allele count < frac*n) for Binomial(n, 0.5)."""
    key = (n, frac)
    if key not in _SKEW:
        t = math.ceil(frac * n) - 1          # minor <= t
        if t < 0:
            _SKEW[key] = 0.0
        else:
            tail = sum(math.comb(n, k) for k in range(0, t + 1)) / 2 ** n
            _SKEW[key] = min(1.0, 2 * tail if 2 * t < n else 1.0)
    return _SKEW[key]


def ranks(v):
    order = sorted(range(len(v)), key=lambda i: v[i])
    r = [0.0] * len(v)
    i = 0
    while i < len(v):
        j = i
        while j + 1 < len(v) and v[order[j + 1]] == v[order[i]]:
            j += 1
        for k in range(i, j + 1):
            r[order[k]] = (i + j) / 2
        i = j + 1
    return r


def pearson(x, y):
    n = len(x)
    mx, my = sum(x) / n, sum(y) / n
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y))
    sx = math.sqrt(sum((a - mx) ** 2 for a in x))
    sy = math.sqrt(sum((b - my) ** 2 for b in y))
    return sxy / (sx * sy) if sx > 0 and sy > 0 else float("nan")


def spearman(x, y, perms, rng):
    pairs = [(a, b) for a, b in zip(x, y) if a is not None and b is not None and math.isfinite(a) and math.isfinite(b)]
    if len(pairs) < 6:
        return None
    rx, ry = ranks([a for a, _ in pairs]), ranks([b for _, b in pairs])
    rho = pearson(rx, ry)
    if not math.isfinite(rho):
        return None
    ge = 0
    ry2 = list(ry)
    for _ in range(perms):
        rng.shuffle(ry2)
        if abs(pearson(rx, ry2)) >= abs(rho) - 1e-12:
            ge += 1
    return {"rho": rho, "p": (ge + 1) / (perms + 1), "n": len(pairs)}


TRANSITIONS = {("C", "T"), ("T", "C"), ("G", "A"), ("A", "G")}


def transition_excess(rows, st, old_year, outgroup, min_hets=100):
    """(old ts - old tv) - (modern ts - modern tv) of the per-het reference share, with a z score from the
    per-het standard errors. None when either group has too few hets in a class."""
    grp = {g: {k: [0, 0.0, 0.0] for k in ("ts", "tv")} for g in ("old", "modern")}
    for r in rows:
        if r["population"] == outgroup:
            continue
        g = "old" if (r["year"] is not None and r["year"] < old_year) else "modern"
        for k in ("ts", "tv"):
            for i in range(3):
                grp[g][k][i] += st[r["sample"]][k][i]
    if any(grp[g][k][0] < min_hets for g in grp for k in grp[g]):
        return None

    def m_v(acc):
        n, s1, s2 = acc
        m = s1 / n
        return m, max(0.0, (s2 - n * m * m) / max(1, n - 1)) / n
    (ot, vot), (ov, vov) = m_v(grp["old"]["ts"]), m_v(grp["old"]["tv"])
    (mt, vmt), (mv, vmv) = m_v(grp["modern"]["ts"]), m_v(grp["modern"]["tv"])
    ex = (ot - ov) - (mt - mv)
    se = math.sqrt(vot + vov + vmt + vmv)
    z = ex / se if se > 0 else 0.0
    return {"old_ts": ot, "old_tv": ov, "modern_ts": mt, "modern_tv": mv, "excess": ex, "z": z,
            "n_old_transition_hets": grp["old"]["ts"][0], "signal": bool(ex > 0.02 and z > 3)}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--vcf", required=True, help="site-filtered VCF (genotype masking applied), with FORMAT/AD")
    ap.add_argument("--popmap", required=True)
    ap.add_argument("--outgroup", default=None)
    ap.add_argument("--ploidy", default="auto")
    ap.add_argument("--callable", default=None, help="callable_sites.json (variant-calling route)")
    ap.add_argument("--pop-call-rate", type=float, default=0.0,
                    help="pi per callable bp counts a SNP for a population only where at least this share of its "
                         "samples is called (the rule the callable bp of --callable used)")
    ap.add_argument("--max-missing", type=float, default=None,
                    help="and only where the share of missing genotypes over all samples is at most this")
    ap.add_argument("--mixture-verdict", default=None,
                    help="mixture_qc_summary.json of the earlier check (before the final sample set): its flags are "
                         "reused, not recomputed, so the two checks cannot disagree (the cohort statistics change "
                         "once flagged samples are excluded)")
    ap.add_argument("--mapping", default=None, help="read_mapping_qc.tsv (variant-calling route)")
    ap.add_argument("--years", default=None, help="sample,year table: old specimens are left out of the bias correlations")
    ap.add_argument("--old-year", type=int, default=1950)
    ap.add_argument("--ab-min-depth", type=int, default=10)
    ap.add_argument("--skew-fraction", type=float, default=0.3)
    ap.add_argument("--ab-max-excess", type=float, default=0.05,
                    help="minimum excess share of lopsided hets for a flag (with the per-bp outlier test)")
    ap.add_argument("--min-hets", type=int, default=30)
    ap.add_argument("--max-sample-missing", type=float, default=None,
                    help="samples with more missing genotypes than this are neither flagged as mixed nor part of the cohort "
                         "the others are compared with (the sample QC removes them)")
    ap.add_argument("--max-sample-missing-old", type=float, default=None,
                    help="the same for specimens collected before --old-year (default: --max-sample-missing)")
    ap.add_argument("--haploid", default=None,
                    help="haploid sample names, one per line, if the VCF still codes them as diploid (--skip_qc)")
    ap.add_argument("--permutations", type=int, default=999)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--out", default="genotype_qc")
    ap.add_argument("--version", action="version", version=VERSION)
    a = ap.parse_args()
    rng = random.Random(a.seed)

    pm = read_popmap(a.popmap)
    callable_ = None
    if a.callable:
        with open(a.callable) as fh:
            callable_ = json.load(fh)
    mapping = {}
    if a.mapping:
        with open(a.mapping) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                mapping[r["sample"]] = r
    years = read_years(a.years)
    haploid = a.ploidy in ("haploid", "1")
    hap_samples = set()
    if a.haploid:
        with open(a.haploid) as fh:
            hap_samples = {ln.split()[0] for ln in fh if ln.strip()}

    samples, idx = None, []
    st = {}
    pop_pi = {}
    has_ad = False
    with open_any(a.vcf) as fh:
        for line in fh:
            if line.startswith("##"):
                if line.startswith("##FORMAT=<ID=AD,"):
                    has_ad = True
                continue
            if line.startswith("#CHROM"):
                samples = line.rstrip("\n").split("\t")[9:]
                idx = [(i, s) for i, s in enumerate(samples) if s in pm]
                for _, s in idx:
                    st[s] = {"called": 0, "missing": 0, "alt": 0, "alleles": 0, "het": 0, "ab_n": 0,
                             "ab_skew": 0, "ab_exp": 0.0, "ab_ref": 0.0,
                             "ts": [0, 0.0, 0.0], "tv": [0, 0.0, 0.0]}   # n, sum, sum of squares
                pop_pi = {p: 0.0 for p in set(pm[s] for _, s in idx)}
                n_in_pop = {p: sum(1 for _, s in idx if pm[s] == p) for p in pop_pi}
                need = {p: max(1, math.ceil(a.pop_call_rate * n - 1e-9)) for p, n in n_in_pop.items()}
                min_called = math.ceil((1 - a.max_missing) * len(idx) - 1e-9) if a.max_missing is not None else 0
                continue
            f = line.rstrip("\n").split("\t")
            if len(f[3]) != 1 or len(f[4]) != 1:
                continue
            keys = f[8].split(":")
            gi = keys.index("GT")
            ai = keys.index("AD") if "AD" in keys else None
            counts = {}
            for i, s in idx:
                v = f[9 + i].split(":")
                gt = v[gi].replace("|", "/")
                al = gt.split("/")
                r = st[s]
                if "." in al:
                    r["missing"] += 1
                    continue
                r["called"] += 1
                if s in hap_samples and len(al) == 2:
                    if al[0] != al[1]:         # a het in a haploid sample is an error
                        r["called"] -= 1
                        r["missing"] += 1
                        continue
                    al = al[:1]
                if haploid and len(al) == 2 and al[0] == al[1]:
                    al = al[:1]
                k = sum(1 for x in al if x == "1")
                r["alt"] += k
                r["alleles"] += len(al)
                c = counts.setdefault(pm[s], [0, 0, 0])
                c[0] += k
                c[1] += len(al)
                c[2] += 1
                if len(al) == 2 and al[0] != al[1]:
                    r["het"] += 1
                    if ai is not None and ai < len(v):
                        try:
                            ref, alt = (int(x) for x in v[ai].split(",")[:2])
                        except ValueError:
                            continue
                        n = ref + alt
                        if n >= a.ab_min_depth:
                            r["ab_n"] += 1
                            r["ab_ref"] += ref / n
                            acc = r["ts" if (f[3], f[4]) in TRANSITIONS else "tv"]
                            acc[0] += 1
                            acc[1] += ref / n
                            acc[2] += (ref / n) ** 2
                            r["ab_skew"] += min(ref, alt) < a.skew_fraction * n
                            r["ab_exp"] += p_skew(n, a.skew_fraction)
            # same site rules as the callable bp (denominator): population call rate, overall missingness
            if sum(c[2] for c in counts.values()) >= min_called:
                for p, (k, n, ns) in counts.items():
                    if n >= 2 and ns >= need[p]:
                        pop_pi[p] += 2.0 * k * (n - k) / (n * (n - 1))
    if samples is None:
        sys.exit("VCF has no #CHROM line")

    cs = (callable_ or {}).get("by_sample", {})
    cp = (callable_ or {}).get("by_population", {})
    rows = []
    for _, s in idx:
        r = st[s]
        tot = r["called"] + r["missing"]
        cb = cs.get(s)
        # alleles per called genotype: 1 for haploid samples (also among diploid ones), 2 for diploid
        pl_s = (r["alleles"] / r["called"]) if r["called"] else (1 if haploid else 2)
        div = (r["alt"] / (pl_s * cb)) if cb else (r["alt"] / r["alleles"] if r["alleles"] else None)
        m = mapping.get(s, {})
        fl = lambda x: float(x) if x not in (None, "") else None   # noqa: E731
        row = {
            "sample": s, "population": pm[s], "year": years.get(s), "ploidy": round(pl_s),
            "called_snps": r["called"], "missing_frac": r["missing"] / tot if tot else None,
            "divergence_from_reference": div,
            "divergence_unit": "alt alleles per callable bp" if cb else "alt allele share at called SNPs",
            "het_calls": r["het"],
            "het_per_callable_bp": r["het"] / cb if cb else None,
            "hets_for_balance": r["ab_n"],
            "ref_fraction_at_hets": r["ab_ref"] / r["ab_n"] if r["ab_n"] else None,
            "ref_fraction_at_transition_hets": r["ts"][1] / r["ts"][0] if r["ts"][0] else None,
            "ref_fraction_at_transversion_hets": r["tv"][1] / r["tv"][0] if r["tv"][0] else None,
            "skewed_het_share": r["ab_skew"] / r["ab_n"] if r["ab_n"] else None,
            "skewed_het_expected": r["ab_exp"] / r["ab_n"] if r["ab_n"] else None,
            "mapping_rate": fl(m.get("mapping_rate")),
            "mismatch_vs_reference": fl(m.get("mismatch_interior")),
            "flags": "",
        }
        if row["skewed_het_share"] is not None:
            row["skewed_het_excess"] = row["skewed_het_share"] - row["skewed_het_expected"]
        else:
            row["skewed_het_excess"] = None
        rows.append(row)

    warnings = []
    # ---- 1. mixtures
    ab_ok = has_ad and not haploid
    mixed = []
    for r in rows:   # excess lopsided hets per callable bp (per called SNP without callable sites)
        ex = r["skewed_het_excess"]
        cb = cs.get(r["sample"])
        denom = cb if cb else r["called_snps"]
        r["lopsided_excess_per_mb"] = (ex * r["hets_for_balance"] / denom * 1e6) if (ex is not None and denom) else None
        r["lopsided_excess_unit"] = "per Mb callable" if cb else "per million called SNPs"
    earlier = None
    if a.mixture_verdict:
        with open(a.mixture_verdict) as fh:
            earlier = set(json.load(fh).get("mixed_samples", []))
    if ab_ok and earlier is not None:
        for r in rows:
            if r["sample"] in earlier:
                r["flags"] = "mixed_or_contaminated"
                mixed.append(r)
    elif ab_ok:
        def enough_data(r):
            old = r["year"] is not None and r["year"] < a.old_year
            cap = a.max_sample_missing_old if old and a.max_sample_missing_old is not None else a.max_sample_missing
            return cap is None or (r["missing_frac"] is not None and r["missing_frac"] <= cap)
        cand = [r for r in rows if r["population"] != a.outgroup and r["hets_for_balance"] >= a.min_hets
                and r["lopsided_excess_per_mb"] is not None and enough_data(r)]
        vals = sorted(r["lopsided_excess_per_mb"] for r in cand)
        if len(vals) >= 5:
            med = vals[len(vals) // 2] if len(vals) % 2 else (vals[len(vals) // 2 - 1] + vals[len(vals) // 2]) / 2
            dev = sorted(abs(v - med) for v in vals)
            mad = 1.4826 * (dev[len(dev) // 2] if len(dev) % 2 else (dev[len(dev) // 2 - 1] + dev[len(dev) // 2]) / 2)
            for r in cand:
                z = (r["lopsided_excess_per_mb"] - med) / mad if mad > 0 else 0.0
                r["lopsided_robust_z"] = z
                if z > 4 and r["skewed_het_excess"] > a.ab_max_excess:
                    r["flags"] = "mixed_or_contaminated"
                    mixed.append(r)
        else:   # too few samples for a cohort comparison: the share criterion alone, doubled
            for r in cand:
                if r["skewed_het_excess"] > 2 * a.ab_max_excess:
                    r["flags"] = "mixed_or_contaminated"
                    mixed.append(r)
        if mixed:
            warnings.append(
                f"{len(mixed)} sample(s) have too many lopsided heterozygotes for one diploid individual "
                f"(minor allele < {a.skew_fraction:.0%} of reads in "
                + ", ".join(f"{r['sample']} {r['skewed_het_share']:.0%} vs {r['skewed_het_expected']:.0%} expected" for r in mixed[:6])
                + ("…" if len(mixed) > 6 else "")
                + "; robust outliers of the cohort in excess lopsided hets per bp): consistent with DNA from two individuals (several organisms in one specimen, or "
                  "contamination). They add false heterozygotes and shared alleles; rerun with --exclude_mixed "
                  "(or leave them out of --popmap) unless the mixture is understood.")
    # ---- 2. reference bias
    ing = [r for r in rows if r["population"] != a.outgroup
           and not (r["year"] is not None and r["year"] < a.old_year)]
    tests = {}
    d = [r["divergence_from_reference"] for r in ing]
    for key, label, sign in (("ref_fraction_at_hets", "reference-allele share at heterozygotes", 1),
                             ("missing_frac", "missingness", 1),
                             ("mapping_rate", "mapping rate", -1)):
        y = [r[key] for r in ing]
        if key == "ref_fraction_at_hets" and not ab_ok:
            continue
        t = spearman(d, y, a.permutations, rng)
        if t:
            t.update({"label": label, "expected_sign_under_bias": sign,
                      "bias_signal": bool(t["rho"] * sign >= 0.5 and t["p"] <= 0.01)})
            tests[key] = t
    by_pop = {}
    for p in sorted({r["population"] for r in rows}):
        rs = [r for r in rows if r["population"] == p]
        mean = lambda k: (sum(r[k] for r in rs if r[k] is not None) / max(1, sum(1 for r in rs if r[k] is not None))  # noqa: E731
                          if any(r[k] is not None for r in rs) else None)
        cb = (cp.get(p) or {}).get("callable_bp")
        by_pop[p] = {"population": p, "n_samples": len(rs), "outgroup": p == a.outgroup,
                     "divergence_from_reference": mean("divergence_from_reference"),
                     "ref_fraction_at_hets": mean("ref_fraction_at_hets"),
                     "missing_frac": mean("missing_frac"), "mapping_rate": mean("mapping_rate"),
                     "callable_bp": cb, "pi_sum": pop_pi.get(p, 0.0),
                     "pi_per_callable_bp": pop_pi.get(p, 0.0) / cb if cb else None}
    ingp = [v for v in by_pop.values() if not v["outgroup"] and v["divergence_from_reference"] is not None]
    closest = min(ingp, key=lambda v: v["divergence_from_reference"])["population"] if ingp else None
    signals = [t for t in tests.values() if t["bias_signal"]]
    if signals:
        warnings.append(
            "Possible reference bias: across samples, "
            + "; ".join(f"{t['label']} {'rises' if t['rho'] > 0 else 'falls'} with divergence from the reference "
                        f"(Spearman ρ = {t['rho']:+.2f}, p = {t['p']:.3f})" for t in signals)
            + f". Populations far from the reference then look less diverse than they are; the closest population "
              f"to the reference is {closest}, so origin estimates pulled toward {closest} need care.")
    # ---- 2b. damage masking: do old specimens show a reference excess at transition hets (C/T, G/A),
    # beyond what modern samples show? Mapping bias acts on both classes; deamination and the default
    # (allele-asymmetric) damage mask act on transitions only.
    dmg = transition_excess(rows, st, a.old_year, a.outgroup) if ab_ok else None
    if dmg and dmg.get("signal"):
        warnings.append(
            f"Old specimens show a reference excess at transition heterozygotes: reference share "
            f"{dmg['old_ts']:.3f} at transitions vs {dmg['old_tv']:.3f} at transversions, against "
            f"{dmg['modern_ts']:.3f} vs {dmg['modern_tv']:.3f} in modern samples (excess {dmg['excess']:+.3f}, "
            f"z = {dmg['z']:.1f}). Residual damage or the allele-asymmetric default mask is pulling museum samples "
            "toward the reference at C/T and G/A sites; rerun with --damage_mask_mode symmetric, or use "
            "--transversions_only.")
    summary = {
        "transition_reference_excess_old": dmg,
        "n_samples": len(rows), "allele_depths": has_ad, "allele_balance_tested": ab_ok,
        "mixed_samples": [r["sample"] for r in mixed],
        "reference_bias_tests": tests,
        "reference_bias_signal": bool(signals),
        "closest_population_to_reference": closest,
        "old_specimens_excluded_from_bias_tests": sum(1 for r in rows if r["year"] is not None and r["year"] < a.old_year),
        "diversity_per_bp": {p: v["pi_per_callable_bp"] for p, v in by_pop.items() if v["pi_per_callable_bp"] is not None},
        "thresholds": {"ab_min_depth": a.ab_min_depth, "skew_fraction": a.skew_fraction,
                       "ab_max_excess": a.ab_max_excess, "min_hets": a.min_hets},
        "warnings": warnings, "version": VERSION,
    }
    if not has_ad:
        summary["note"] = "no FORMAT/AD in the VCF: allele-balance and reference-allele-share checks skipped"
    elif haploid:
        summary["note"] = "--ploidy haploid: heterozygous calls are masked, so allele-balance checks are skipped"

    cols = ["sample", "population", "year", "ploidy", "called_snps", "missing_frac", "divergence_from_reference",
            "divergence_unit", "het_calls", "het_per_callable_bp", "hets_for_balance", "ref_fraction_at_hets",
            "ref_fraction_at_transition_hets", "ref_fraction_at_transversion_hets",
            "skewed_het_share", "skewed_het_expected", "skewed_het_excess", "lopsided_excess_per_mb",
            "lopsided_excess_unit", "lopsided_robust_z", "mapping_rate",
            "mismatch_vs_reference", "flags"]
    with open(f"{a.out}_samples.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: ("" if r.get(k) is None else (f"{r[k]:.6g}" if isinstance(r[k], float) else r[k])) for k in cols})
    pcols = ["population", "n_samples", "outgroup", "divergence_from_reference", "ref_fraction_at_hets",
             "missing_frac", "mapping_rate", "callable_bp", "pi_sum", "pi_per_callable_bp"]
    with open(f"{a.out}_populations.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=pcols, delimiter="\t")
        w.writeheader()
        for v in by_pop.values():
            w.writerow({k: ("" if v.get(k) is None else (f"{v[k]:.6g}" if isinstance(v[k], float) else v[k])) for k in pcols})
    with open(f"{a.out}_summary.json", "w") as fh:
        json.dump(summary, fh, indent=1)

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return
    pops = sorted({r["population"] for r in rows})
    cmap = plt.get_cmap("tab10")
    col = {p: cmap(i % 10) for i, p in enumerate(pops)}
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    have = [r for r in rows if r["skewed_het_excess"] is not None]
    if have:
        ax[0].bar(range(len(have)), [r["lopsided_excess_per_mb"] or 0 for r in have], color=[col[r["population"]] for r in have],
                  edgecolor=["k" if r["flags"] else "none" for r in have])
        ax[0].set_xticks(range(len(have)))
        ax[0].set_xticklabels([r["sample"] + (" *" if r["flags"] else "") for r in have], rotation=90, fontsize=7)
        ax[0].set_ylabel(f"excess lopsided hets ({have[0]['lopsided_excess_unit']})")
        ax[0].set_title("Allele balance (mixture check)")
    else:
        ax[0].text(0.5, 0.5, "no allele depths", ha="center", transform=ax[0].transAxes)
    y_key = "ref_fraction_at_hets" if ab_ok else "missing_frac"
    for r in rows:
        if r["divergence_from_reference"] is not None and r[y_key] is not None:
            ax[1].scatter(r["divergence_from_reference"], r[y_key], color=col[r["population"]], s=22,
                          marker="^" if r["year"] is not None and r["year"] < a.old_year else "o")
    for p in pops:
        ax[1].scatter([], [], color=col[p], label=p)
    ax[1].legend(fontsize=7, frameon=False)
    ax[1].set_xlabel("divergence from reference")
    ax[1].set_ylabel("reference-allele share at hets" if ab_ok else "missingness")
    ax[1].set_title("Reference bias check (▲ old specimens)")
    fig.tight_layout()
    fig.savefig(f"{a.out}.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
