#!/usr/bin/env python3
"""Callable sites from per-sample GVCFs, under the same rules the VCF QC applies to the SNPs.

A position is callable in a sample when its GVCF record (reference block or variant site) has
GQ >= --min-gq and depth >= --min-dp (MIN_DP for blocks, DP for sites): the genotype masking of
VCF_SITE_FILTER. It is callable in a population when at least --pop-call-rate of the population's
samples are (BCFTOOLS_FILTER's per-population call rate; at least one sample), and jointly callable
when every ingroup population is, the summed depth is not above --max-depth-factor x its median
(the paralog filter), and, if --max-missing is set, enough samples overall are callable (all samples,
outgroup included, as bcftools F_MISSING counts them). With --vcf (the raw joint VCF), positions where
VCF_SITE_FILTER cannot keep a biallelic SNP are removed as well: other variant types, and --snp-gap bp
around indels. The per-population counts pass the same site masks (depth cap, indel windows, missingness).

The joint count is the genome-wide callable length for GADMA's absolute units: it is the denominator
of the same filtered SNP set (each fit then scales it by its spectrum's site fraction). Per-population
and per-sample counts give diversity per callable base pair.

Writes {out}.json and {out}.tsv.
"""
import argparse
import json
import math
import subprocess
import sys

import numpy as np

from demorigin_version import VERSION  # noqa: E402
from demorigin_io import read_popmap  # noqa: E402


def read_fai(path):
    contigs = []
    with open(path) as fh:
        for line in fh:
            f = line.split("\t")
            contigs.append((f[0], int(f[1])))
    return contigs


def sample_intervals(gvcf, offsets, min_dp, min_gq):
    """(start, end, dp, callable) in genome coordinates for every GVCF record.
    Streamed into compact arrays: a whole-genome GVCF has millions of blocks, and holding bcftools' text
    output plus Python lists of them took gigabytes per sample."""
    from array import array
    fmt = "%CHROM\t%POS0\t%END\t[%GQ]\t[%MIN_DP]\t[%DP]\t[%GT]\n"
    st, en, dp, ok = array("q"), array("q"), array("q"), array("b")
    proc = subprocess.Popen(["bcftools", "query", "-f", fmt, gvcf], stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                            text=True, bufsize=1 << 20)
    for line in proc.stdout:
        c, p0, end, gq, mdp, d, gt = line.rstrip("\n").split("\t")
        off = offsets.get(c)
        if off is None:
            continue
        s = int(p0)
        e = int(end) if end not in (".", "") else s + 1
        depth = mdp if mdp not in (".", "") else d
        depth = int(depth) if depth not in (".", "") else 0
        q = int(float(gq)) if gq not in (".", "") else 0
        st.append(off + s)
        en.append(off + e)
        dp.append(depth)
        ok.append("." not in gt and depth >= min_dp and q >= min_gq)
    err = proc.stderr.read()
    if proc.wait() != 0:
        sys.exit(f"bcftools query failed on {gvcf}: {err.strip()}")
    return (np.frombuffer(st, np.int64) if len(st) else np.zeros(0, np.int64),
            np.frombuffer(en, np.int64) if len(en) else np.zeros(0, np.int64),
            np.frombuffer(dp, np.int64) if len(dp) else np.zeros(0, np.int64),
            np.frombuffer(ok, np.int8).astype(bool) if len(ok) else np.zeros(0, bool))


def variant_exclusion(vcf, offsets, G, gap):
    """Positions where VCF_SITE_FILTER cannot keep a biallelic SNP: every record that is not one (indels,
    MNPs, multiallelic sites) and, for indels, --snp-gap bp on either side of its span (bcftools --SnpGap)."""
    mask = np.zeros(G + 1, np.int32)
    q = subprocess.run(["bcftools", "query", "-e", 'TYPE="snp" && N_ALT=1', "-f", "%CHROM\t%POS0\t%REF\t%ALT\n", vcf],
                       capture_output=True, text=True, check=True)
    st, en = [], []
    for line in q.stdout.splitlines():
        c, p0, ref, alt = line.split("\t")
        off = offsets.get(c)
        if off is None:
            continue
        s, L = int(p0), len(ref)
        indel = any(len(x) != L for x in alt.split(",") if not x.startswith("<") and x != "*")
        g = gap if indel else 0
        st.append(off + max(0, s - g))
        en.append(off + s + L + g)
    if st:
        st, en = np.asarray(st, np.int64), np.minimum(np.asarray(en, np.int64), G)
        np.add.at(mask, st, 1)
        np.add.at(mask, en, -1)
    return np.cumsum(mask)[:G] > 0


def site_quality_survival(summary):
    """Share of biallelic SNPs kept by VCF_SITE_FILTER's site-quality step (QUAL / GATK hard filters)."""
    rows = {}
    with open(summary) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 2 and f[1].isdigit():
                rows[f[0]] = int(f[1])
    b, q = rows.get("biallelic_snps"), rows.get("site_quality")
    return (q / b) if b and q is not None else None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gvcfs", nargs="+", required=True)
    ap.add_argument("--samples", nargs="+", required=True, help="sample name of each GVCF, same order")
    ap.add_argument("--popmap", required=True, help="samples to use (e.g. the QC-cleaned popmap)")
    ap.add_argument("--outgroup", default=None)
    ap.add_argument("--fai", required=True)
    ap.add_argument("--min-dp", type=int, default=4)
    ap.add_argument("--min-gq", type=int, default=20)
    ap.add_argument("--pop-call-rate", type=float, default=0.5)
    ap.add_argument("--max-missing", type=float, default=None)
    ap.add_argument("--max-depth-factor", type=float, default=2.0)
    ap.add_argument("--site-filter-summary", default=None,
                    help="VCF_SITE_FILTER *.site_filter_summary.tsv: use its INFO/DP cap (same rule as the SNPs)")
    ap.add_argument("--vcf", default=None,
                    help="raw joint VCF (VCF_SITE_FILTER input): positions where its SnpGap / biallelic-SNP rules "
                         "would drop a SNP are removed from the callable sites too")
    ap.add_argument("--snp-gap", type=int, default=0, help="VCF_SITE_FILTER --SnpGap (bp around indels)")
    ap.add_argument("--per-sample-only", action="store_true",
                    help="only per-sample callable bp (no population arrays; for the mixture check before sample QC)")
    ap.add_argument("--out", default="callable_sites")
    ap.add_argument("--version", action="version", version=VERSION)
    a = ap.parse_args()
    if len(a.gvcfs) != len(a.samples):
        sys.exit("--gvcfs and --samples differ in length")

    contigs = read_fai(a.fai)
    offsets, G = {}, 0
    for c, L in contigs:
        offsets[c] = G
        G += L
    pm = read_popmap(a.popmap)
    every = list(zip(a.samples, a.gvcfs))
    use = [(s, g) for s, g in every if s in pm]
    pops = sorted({pm[s] for s, _ in use if pm[s] != a.outgroup})
    if not pops:
        sys.exit("no ingroup samples of the popmap among the GVCFs")

    if a.per_sample_only:
        per_sample = {}
        for s, g in use:
            st, en, dp, ok = sample_intervals(g, offsets, a.min_dp, a.min_gq)
            per_sample[s] = int((en[ok] - st[ok]).sum())
        res = {"genome_length": G, "by_sample": per_sample, "per_sample_only": True,
               "rules": {"min_dp": a.min_dp, "min_gq": a.min_gq}, "version": VERSION}
        with open(f"{a.out}.json", "w") as fh:
            json.dump(res, fh, indent=1)
        with open(f"{a.out}.tsv", "w") as fh:
            fh.write("level\tname\tn_samples\tcallable_bp\tfraction_of_genome\n")
            for s, v in per_sample.items():
                fh.write(f"sample\t{s}\t1\t{v}\t{v / G:.4f}\n")
        return

    # difference arrays: +1 at start, -1 at end -> cumulative sum = per-position count
    cnt = {p: np.zeros(G + 1, np.int32) for p in pops}
    tot = np.zeros(G + 1, np.int32)
    dps = np.zeros(G + 1, np.int64)
    per_sample = {}
    n_pop = {p: 0 for p in pops}
    for s, g in every:
        st, en, dp, ok = sample_intervals(g, offsets, a.min_dp, a.min_gq)
        # summed depth over ALL samples, like INFO/DP of the joint VCF the SNP depth cap is set on
        np.add.at(dps, st, dp)
        np.add.at(dps, en, -dp)
        if s not in pm:
            continue
        per_sample[s] = int((en[ok] - st[ok]).sum())
        np.add.at(tot, st[ok], 1)
        np.add.at(tot, en[ok], -1)
        p = pm[s]
        if p == a.outgroup:
            continue
        n_pop[p] += 1
        np.add.at(cnt[p], st[ok], 1)
        np.add.at(cnt[p], en[ok], -1)
        print(f"{s}: {per_sample[s]:,} callable bp", file=sys.stderr)

    # site-level masks shared by the joint and the per-population counts (the SNPs pass the same ones)
    depth = np.cumsum(dps)[:G]
    del dps
    n_in = sum(n_pop.values())
    n_all = len(per_sample)          # every popmap sample, outgroup included, as bcftools F_MISSING counts
    site_ok = np.ones(G, bool)
    if a.max_missing is not None:
        site_ok &= np.cumsum(tot)[:G] >= math.ceil((1 - a.max_missing) * n_all - 1e-9)
    pop_ok = {}
    joint = site_ok.copy()
    for p in pops:
        need = max(1, math.ceil(a.pop_call_rate * n_pop[p] - 1e-9))
        pop_ok[p] = (np.cumsum(cnt[p])[:G] >= need, need)
        joint &= pop_ok[p][0]
        del cnt[p]
    med = float(np.median(depth[joint])) if joint.any() else 0.0
    cap, cap_source = (a.max_depth_factor * med if med > 0 else None), "callable-site median"
    if a.site_filter_summary:
        import re
        with open(a.site_filter_summary) as fh:
            m = re.search(r"INFO/DP > (\d+)", fh.read())
        if m:
            cap, cap_source = float(m.group(1)), "VCF_SITE_FILTER (same cap as the SNPs)"
    before_depth = int(joint.sum())
    if cap:
        depth_ok = depth <= cap
        joint &= depth_ok
    else:
        depth_ok = np.ones(G, bool)
    removed_depth = before_depth - int(joint.sum())
    # positions where the SNP filter cannot keep a SNP: within --snp-gap of an indel, other variant types
    gap_ok = ~variant_exclusion(a.vcf, offsets, G, a.snp_gap) if a.vcf else np.ones(G, bool)
    before_gap = int(joint.sum())
    joint &= gap_ok
    removed_gap = before_gap - int(joint.sum())
    by_pop = {}
    for p in pops:
        c, need = pop_ok[p]
        by_pop[p] = {"n_samples": n_pop[p], "samples_needed": need,
                     "callable_bp": int((c & site_ok & depth_ok & gap_ok).sum()),
                     "callable_bp_before_site_masks": int(c.sum())}
    # SNPs removed by site-quality filters (QUAL, GATK hard filters) have no position rule to mirror here;
    # their share is reported and can scale the absolute-units length (--scale_length_by_site_filters)
    surv = site_quality_survival(a.site_filter_summary) if a.site_filter_summary else None
    res = {
        "genome_length": G,
        "joint_callable_bp": int(joint.sum()),
        "joint_callable_fraction": float(joint.sum() / G) if G else 0.0,
        "removed_by_depth_cap": removed_depth,
        "removed_near_indels": removed_gap,
        "snp_gap": a.snp_gap if a.vcf else None,
        "site_quality_snp_survival": surv,
        "depth_median": med, "depth_cap": cap, "depth_cap_source": cap_source,
        "by_population": by_pop,
        "by_sample": per_sample,
        "rules": {"min_dp": a.min_dp, "min_gq": a.min_gq, "pop_call_rate": a.pop_call_rate,
                  "max_missing": a.max_missing, "max_missing_counts": "all samples incl. outgroup",
                  "max_depth_factor": a.max_depth_factor, "outgroup": a.outgroup},
        "version": VERSION,
    }
    with open(f"{a.out}.json", "w") as fh:
        json.dump(res, fh, indent=1)
    with open(f"{a.out}.tsv", "w") as fh:
        fh.write("level\tname\tn_samples\tcallable_bp\tfraction_of_genome\n")
        fh.write(f"joint\tall_ingroup_populations\t{n_in}\t{res['joint_callable_bp']}\t{res['joint_callable_fraction']:.4f}\n")
        for p, v in by_pop.items():
            fh.write(f"population\t{p}\t{v['n_samples']}\t{v['callable_bp']}\t{v['callable_bp'] / G:.4f}\n")
        for s, v in per_sample.items():
            fh.write(f"sample\t{s}\t1\t{v}\t{v / G:.4f}\n")
    print(f"jointly callable: {res['joint_callable_bp']:,} of {G:,} bp ({res['joint_callable_fraction']:.1%})",
          file=sys.stderr)


if __name__ == "__main__":
    main()
