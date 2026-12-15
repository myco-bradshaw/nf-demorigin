#!/usr/bin/env python3
"""
old_sample_sensitivity.py — do conclusions depend on old (museum) specimens?

Recomputes the fast statistics twice, with all samples and with only specimens
collected in or after --threshold-year (samples of unknown year are kept in both):

  per population : expected heterozygosity, pi, theta_W, Tajima's D
                   (both versions projected to the SAME sample size, so differences are
                   not just a sample-size effect)
  per pair       : psi with block-bootstrap SE (if alleles are polarised)
  per specimen   : fraction of private singletons that are C>T/G>A transitions
                   (postmortem-damage proxy; high in damaged old specimens)

Flags: populations whose Tajima's D or He shift strongly, psi pairs whose sign or
significance (|z| >= 3) changes, and populations that lose too many samples.

Outputs: <out>_populations.tsv, <out>_psi.tsv, <out>_samples.tsv, <out>_summary.json
"""
import argparse
import gzip
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
from demorigin_tools import (auto_projection, haversine, hyper_vec, load_counts, make_blocks,  # noqa: E402
                             psi_blocks, read_popmap, read_sample_coords, run_tdoa, sfs_stats,
                             subset_sites, transversion_mask)
from collections import Counter  # noqa: E402

from demorigin_version import VERSION  # noqa: E402,F401  (single source of the version)
from demorigin_io import read_years  # noqa: E402


def damage_proxy(vcf, samples):
    """Per sample: private singletons (allele seen in exactly one sample, once) and the
    fraction that are C>T or G>A relative to REF."""
    tot = dict.fromkeys(samples, 0)
    trans = dict.fromkeys(samples, 0)
    opener = gzip.open if vcf.endswith((".gz", ".bgz")) else open
    idx = None
    with opener(vcf, "rt") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            f = line.rstrip("\n").split("\t")
            if line.startswith("#CHROM"):
                idx = {s: i for i, s in enumerate(f[9:]) if s in tot}
                continue
            ref, alt = f[3].upper(), f[4].upper()
            if len(ref) != 1 or len(alt) != 1:
                continue
            gi = f[8].split(":").index("GT")
            carriers = []
            for s, i in idx.items():
                g = f[9 + i].split(":")[gi].replace("|", "/").split("/")
                n = sum(1 for a in g if a == "1")
                if n:
                    carriers.append((s, n))
            if len(carriers) == 1 and carriers[0][1] == 1:
                s = carriers[0][0]
                tot[s] += 1
                trans[s] += (ref, alt) in (("C", "T"), ("G", "A"))
    return {s: (tot[s], trans[s] / tot[s] if tot[s] else float("nan")) for s in samples}


def pop_stats(data, pops, proj):
    """Genome-wide TOTALS (not per-SNP means): per-SNP averages depend on which sites are
    variable in the sample set, so they shift even for populations whose samples did not change.
    Sites monomorphic in a population contribute zero to its totals in both versions."""
    out = {}
    for p in pops:
        n = data["n"][p].astype(float)
        d = data["d"][p].astype(float)
        ok = n >= 2
        q = d[ok] / n[ok]
        he = float((n[ok] / (n[ok] - 1) * 2 * q * (1 - q)).sum()) if ok.any() else float("nan")
        m = proj.get(p, 0)
        if m >= 4:
            S, pi, tw, D, used = sfs_stats(data["n"][p], data["d"][p], m)
            out[p] = {"He": he, "pi": pi, "thetaW": tw, "D": D, "proj_n": m}
        else:
            out[p] = {"He": he, "pi": float("nan"), "thetaW": float("nan"), "D": float("nan"), "proj_n": m}
    return out


def stats_from_xi(xi):
    """pi and Tajima's D from a projected (unfolded-orientation) SFS vector."""
    n = len(xi) - 1
    k = np.arange(n + 1)
    S = xi[1:n].sum()
    pi = (xi * k * (n - k)).sum() / (n * (n - 1) / 2)
    a1 = (1.0 / np.arange(1, n)).sum()
    a2 = (1.0 / np.arange(1, n) ** 2).sum()
    b1, b2 = (n + 1) / (3 * (n - 1)), 2 * (n * n + n + 3) / (9 * n * (n - 1))
    c1, c2 = b1 - 1 / a1, b2 - (n + 2) / (a1 * n) + a2 / a1 ** 2
    e1, e2 = c1 / a1, c2 / (a1 ** 2 + a2)
    var = e1 * S + e2 * S * (S - 1)
    D = (pi - S / a1) / np.sqrt(var) if var > 0 else np.nan
    return pi, D


def xi_by_block(data, p, m, block_bp):
    """Projected SFS of population p accumulated per genomic block (chrom, pos // block_bp)."""
    out = {}
    nvec, dvec = data["n"][p], data["d"][p]
    ok = nvec >= m
    keys = Counter(zip(data["chrom"][ok].tolist(), (data["pos"][ok] // block_bp).tolist(),
                       nvec[ok].tolist(), dvec[ok].tolist()))
    for (c, b, N, K), cnt in keys.items():
        out.setdefault((c, b), np.zeros(m + 1))
        out[(c, b)] += cnt * hyper_vec(int(N), int(K), m)
    return out


def paired_shift(xa, xb, nboot, seed):
    """Point estimates and paired block-bootstrap SE of the change (modern - all) in pi (relative) and D."""
    keys = sorted(set(xa) | set(xb))
    m = len(next(iter(xa.values()))) if xa else 0
    A = np.array([xa.get(k, np.zeros(m)) for k in keys])
    B = np.array([xb.get(k, np.zeros(m)) for k in keys])
    pa, Da = stats_from_xi(A.sum(0))
    pb, Db = stats_from_xi(B.sum(0))
    rng = np.random.default_rng(seed)
    dpi, dD = [], []
    for _ in range(max(nboot, 2)):
        idx = rng.integers(0, len(keys), len(keys))
        p1, D1 = stats_from_xi(A[idx].sum(0))
        p2, D2 = stats_from_xi(B[idx].sum(0))
        if p1 > 0:
            dpi.append((p2 - p1) / p1)
        dD.append(D2 - D1)
    return {"D_all": Da, "D_modern": Db, "dD": Db - Da, "dD_se": float(np.nanstd(dD, ddof=1)),
            "pi_all": pa, "pi_modern": pb, "dpi": (pb - pa) / pa if pa else np.nan,
            "dpi_se": float(np.nanstd(dpi, ddof=1)) if len(dpi) > 1 else np.nan, "blocks": len(keys)}


def vcf_samples(vcf):
    opener = gzip.open if vcf.endswith((".gz", ".bgz")) else open
    with opener(vcf, "rt") as fh:
        for line in fh:
            if line.startswith("#CHROM"):
                return line.rstrip("\n").split("\t")[9:]
    return []


def mean_signed(units, pairs, NUM, DEN, m):
    psi = NUM.sum(0) / np.maximum(DEN.sum(0), 1e-300) / m
    out = {}
    for u in range(len(units)):
        vals = [(psi[k] if i == u else -psi[k]) for k, (i, j) in enumerate(pairs) if u in (i, j)]
        out[units[u]] = float(np.mean(vals)) if vals else np.nan
    return out


def specimen_check(a, pm, old, years, flags):
    """Per-specimen psi: (1) damage check — mean signed psi on all SNPs vs transversions only. Damage at
    shared variable sites typically pulls a specimen TOWARD the source (psi conditions on sites derived
    in both specimens; damage adds derived copies where the partner already has one), so the test is two-sided;
    (2) origin shift — per-specimen TDOA origin with all specimens vs modern specimens only."""
    import argparse as _ap
    opops = [p.strip() for p in a.origin_pops.split(",")] if a.origin_pops else \
        [p for p in dict.fromkeys(pm.values()) if p != a.outgroup]
    in_vcf = set(vcf_samples(a.vcf))
    specs = [s for s, p in pm.items() if p in opops and s in in_vcf]
    pm_s = {s: s for s in specs}
    if a.outgroup:
        pm_s.update({s: a.outgroup for s, p in pm.items() if p == a.outgroup})
    dat = load_counts(a.vcf, pm_s, specs, a.ancestral, a.outgroup, a.ploidy)
    m = a.psi_n
    units = [s for s in specs if dat["max_n"][s] >= m]
    if len(units) < 3:
        return [], {}
    block, nb = make_blocks(dat, a.block_bp)
    pairs, NUM, DEN = psi_blocks(dat, units, m, block, nb)
    ms_all = mean_signed(units, pairs, NUM, DEN, m)
    tv = transversion_mask(dat)
    ms_tv = {}
    if tv.sum() >= 1000:
        dtv = subset_sites(dat, tv)
        btv, nbt = make_blocks(dtv, a.block_bp)
        ptv, Ntv, Dtv = psi_blocks(dtv, units, m, btv, nbt)
        ms_tv = mean_signed(units, ptv, Ntv, Dtv, m)
    rows = []
    shift = {u: ms_all[u] - ms_tv[u] for u in units if u in ms_tv}
    mod = np.array([v for u, v in shift.items() if u not in old and np.isfinite(v)])
    mu, sd = (mod.mean(), mod.std(ddof=1)) if len(mod) > 2 else (np.nan, np.nan)
    flagged = []
    for u in units:
        sh_ = shift.get(u, np.nan)
        z = (sh_ - mu) / sd if np.isfinite(sh_) and sd and sd > 0 else np.nan
        bad = bool(u in old and np.isfinite(z) and abs(z) > 3)
        if bad:
            flagged.append(u)
        rows.append({"sample": u, "population": pm[u], "year": years.get(u), "old": u in old,
                     "mean_psi_all_snps": ms_all[u], "mean_psi_transversions": ms_tv.get(u, np.nan),
                     "transition_shift": sh_, "shift_z_vs_modern": z, "damage_flag": bad})
    if flagged:
        toward = [u for u in flagged if shift[u] < mu]
        flags.append(f"Per-specimen ψ: {len(flagged)} old specimen(s) shift by > 3 SD beyond modern specimens when "
                     "transitions are included, consistent with DNA damage: " + ", ".join(flagged[:8]) + ". "
                     + (f"{len(toward)} look CLOSER to the source on all SNPs: damage adds derived copies at sites the "
                        "other specimen already carries, and ψ counts only sites derived in both, so damaged "
                        "specimens are pulled toward the inferred origin. " if toward else
                        "They look farther from the source on all SNPs. ")
                     + "Use --transversions_only for per-specimen ψ/TDOA.")
    out = {"n_specimens": len(units), "damage_flagged": flagged}
    # origin shift with vs without old specimens (needs specimen coordinates)
    if a.sample_coords:
        sc = read_sample_coords(a.sample_coords)
        ns = _ap.Namespace(grid_step=a.grid_step, grid_margin=a.grid_margin, seed=a.seed,
                           bootstrap=max(a.bootstrap // 2, 10), out=a.out + "_tdoa")
        cu = [u for u in units if u in sc]
        modern = [u for u in cu if u not in old]
        if len(cu) >= 3 and len(modern) >= 3 and len(modern) < len(cu):
            def tdoa(sub, tag):
                idx = {u: k for k, u in enumerate(sub)}
                keep = [k for k, (i, j) in enumerate(pairs) if units[i] in idx and units[j] in idx]
                sp = [(idx[units[pairs[k][0]]], idx[units[pairs[k][1]]]) for k in keep]
                return run_tdoa(sub, sc, sp, NUM[:, keep], DEN[:, keep], m, ns, tag)
            o_all, ci_all = tdoa(cu, "_all")
            o_mod, ci_mod = tdoa(modern, "_modern")
            dkm = float(haversine(o_all["latitude"], o_all["longitude"], o_mod["latitude"], o_mod["longitude"]))
            half = 0.0
            if ci_all:
                half = float(haversine(ci_all["lat"][0], ci_all["lon"][0], ci_all["lat"][1], ci_all["lon"][1])) / 2
            out.update({"origin_all": [o_all["latitude"], o_all["longitude"]],
                        "origin_modern": [o_mod["latitude"], o_mod["longitude"]],
                        "origin_shift_km": dkm, "origin_ci_half_width_km": half})
            if dkm > max(250.0, half):
                flags.append(f"Per-specimen origin moves {dkm:.0f} km when old specimens are excluded "
                             f"(beyond the bootstrap CI half-width of {half:.0f} km): the inferred entry point "
                             "depends on old specimens.")
    return rows, out


def psi_table(data, pops, m, block_bp, nboot, seed):
    block, nb = make_blocks(data, block_bp)
    pairs, NUM, DEN = psi_blocks(data, pops, m, block, nb)
    psi = NUM.sum(0) / np.maximum(DEN.sum(0), 1e-300) / m
    rng = np.random.default_rng(seed)
    boots = [NUM[idx].sum(0) / np.maximum(DEN[idx].sum(0), 1e-300) / m
             for idx in (rng.integers(0, nb, nb) for _ in range(max(nboot, 2)))]
    se = np.array(boots).std(0, ddof=1)
    return {(pops[i], pops[j]): (float(psi[k]), float(se[k])) for k, (i, j) in enumerate(pairs)}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--popmap", required=True)
    ap.add_argument("--years", required=True, help="sample,year table (year may be N/A)")
    ap.add_argument("--damage-vcf", default=None,
                    help="VCF for the damage proxy: after site QC but BEFORE transversion filtering and LD "
                         "thinning (those remove the C>T/G>A sites and private singletons it counts). "
                         "Default: --vcf")
    ap.add_argument("--threshold-year", type=int, default=1950)
    ap.add_argument("--ancestral", choices=["outgroup", "aa", "ref", "none"], default="none")
    ap.add_argument("--outgroup", default=None)
    ap.add_argument("--ploidy", default="auto")
    ap.add_argument("--transversions-only", action="store_true", help="main analyses already exclude transitions")
    ap.add_argument("--psi-n", type=int, default=2)
    ap.add_argument("--block-bp", type=int, default=1000000,
                    help="genomic block (bp) for the psi and D / pi block bootstraps")
    ap.add_argument("--coords", default=None, help="population coordinates (for --origin-pops)")
    ap.add_argument("--sample-coords", default=None,
                    help="sample,latitude,longitude: per-specimen psi damage check and origin shift")
    ap.add_argument("--origin-pops", default=None, help="populations for the per-specimen origin search")
    ap.add_argument("--grid-step", type=float, default=0.25)
    ap.add_argument("--grid-margin", type=float, default=5.0)
    ap.add_argument("--bootstrap", type=int, default=100)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--out", required=True)
    ap.add_argument("--version", action="version", version=VERSION)
    a = ap.parse_args()
    a.ploidy = {"haploid": "1", "diploid": "2"}.get(a.ploidy, a.ploidy)

    pm = read_popmap(a.popmap)
    years = read_years(a.years)
    pops = [p for p in dict.fromkeys(pm.values()) if p != a.outgroup]
    old = {s for s, p in pm.items() if p != a.outgroup and years.get(s) is not None and years[s] < a.threshold_year}
    pm_new = {s: p for s, p in pm.items() if s not in old}
    data_all = load_counts(a.vcf, pm, pops, a.ancestral, a.outgroup, a.ploidy)
    n_new = {p: sum(1 for s, q in pm_new.items() if q == p) for p in pops}
    keep_pops = [p for p in pops if n_new[p] > 0]
    data_new = load_counts(a.vcf, pm_new, keep_pops, a.ancestral, a.outgroup, a.ploidy) if keep_pops else None

    # same projection in both versions: the smaller of the two auto projections
    proj = {}
    for p in pops:
        m_all = auto_projection(data_all["n"][p])
        m_new = auto_projection(data_new["n"][p]) if data_new and p in keep_pops else 0
        proj[p] = min(m_all, m_new) if m_new else 0
    st_all = pop_stats(data_all, pops, proj)

    rows, flags = [], []
    for p in pops:
        n_all = sum(1 for q in pm.values() if q == p)
        n_old = sum(1 for s in old if pm[s] == p)
        A = st_all[p]
        sh = None
        if proj[p] >= 4 and data_new and p in keep_pops:
            # paired block bootstrap: the same genomic blocks are resampled in both versions
            sh = paired_shift(xi_by_block(data_all, p, proj[p], a.block_bp),
                              xi_by_block(data_new, p, proj[p], a.block_bp), a.bootstrap, a.seed)
        dD = sh["dD"] if sh else np.nan
        dD_se = sh["dD_se"] if sh else np.nan
        dpi = sh["dpi"] if sh else np.nan
        dpi_se = sh["dpi_se"] if sh else np.nan
        zD = dD / dD_se if sh and dD_se > 0 else np.nan
        zpi = dpi / dpi_se if sh and dpi_se and dpi_se > 0 else np.nan
        rows.append({"population": p, "n_all": n_all, "n_old": n_old, "n_modern": n_all - n_old,
                     "proj_n": proj[p], "pi_rel_change": dpi, "pi_rel_change_se": dpi_se, "pi_change_z": zpi,
                     "tajimas_D_all": sh["D_all"] if sh else A["D"], "tajimas_D_modern": sh["D_modern"] if sh else np.nan,
                     "tajimas_D_change": dD, "tajimas_D_change_se": dD_se, "tajimas_D_change_z": zD,
                     "bootstrap_blocks": sh["blocks"] if sh else 0})
        if n_old and n_all - n_old < 3:
            flags.append(f"{p}: only {n_all - n_old} specimens left without old samples — modern-only statistics "
                         "are unreliable here.")
        if sh and n_old and np.isfinite(zD) and abs(zD) >= 2:
            flip = np.sign(sh["D_all"]) != np.sign(sh["D_modern"])
            flags.append(f"{p}: Tajima's D changes by {dD:+.2f} ± {dD_se:.2f} (SE) without old specimens "
                         f"({sh['D_all']:+.2f} → {sh['D_modern']:+.2f}; z = {zD:+.1f})"
                         + (" — the sign flips, so expansion vs bottleneck readings depend on old samples."
                            if flip else "."))
        if sh and n_old and np.isfinite(zpi) and abs(zpi) >= 2 and abs(dpi) > 0.05:
            flags.append(f"{p}: diversity (π, same sample size) changes by {dpi * 100:+.0f}% ± {dpi_se * 100:.0f}% "
                         f"without old specimens (z = {zpi:+.1f}) — old samples may carry damage-inflated variation.")

    psi_rows = []
    few = {p for p in pops if n_new[p] < 3 and any(pm[s] == p for s in old)}   # too few modern specimens to compare
    if a.ancestral != "none" and len(keep_pops) >= 2 and old:
        T_all = psi_table(data_all, pops, a.psi_n, a.block_bp, a.bootstrap, a.seed)
        T_new = psi_table(data_new, keep_pops, a.psi_n, a.block_bp, a.bootstrap, a.seed)
        for (i, j), (v, se) in T_all.items():
            v2, se2 = T_new.get((i, j), (np.nan, np.nan))
            z, z2 = (v / se if se > 0 else np.nan), (v2 / se2 if se2 and se2 > 0 else np.nan)
            changed = ""
            if np.isfinite(z) and np.isfinite(z2):
                if np.sign(v) != np.sign(v2) and max(abs(z), abs(z2)) >= 2:
                    changed = "direction flips"
                elif (abs(z) >= 3) != (abs(z2) >= 3):
                    changed = "significance changes"
            if changed and (i in few or j in few):
                changed += " (not flagged: < 3 modern specimens in " + ",".join(x for x in (i, j) if x in few) + ")"
            psi_rows.append({"pop_i": i, "pop_j": j, "psi_all": v, "z_all": z, "psi_modern": v2, "z_modern": z2,
                             "change": changed})
            if changed and "not flagged" not in changed:
                flags.append(f"ψ({i},{j}): {changed} without old specimens (z {z:+.1f} → {z2:+.1f}).")

    spec_rows, spec_summary = ([], {})
    if a.ancestral != "none":
        spec_rows, spec_summary = specimen_check(a, pm, old, years, flags)

    dmg = damage_proxy(a.damage_vcf or a.vcf, [s for s, p in pm.items() if p != a.outgroup])
    srows = []
    fr = [v[1] for s, v in dmg.items() if np.isfinite(v[1]) and v[0] >= 20 and s not in old]
    base = float(np.median(fr)) if fr else float("nan")
    for s, p in pm.items():
        if p == a.outgroup:
            continue
        nsing, f = dmg.get(s, (0, float("nan")))
        srows.append({"sample": s, "population": p, "year": years.get(s), "old": s in old,
                      "private_singletons": nsing, "ct_ga_fraction": f,
                      "excess_vs_modern_median": (f - base) if np.isfinite(f) and np.isfinite(base) else np.nan})
    dam = [r for r in srows if r["old"] and np.isfinite(r["excess_vs_modern_median"]) and r["excess_vs_modern_median"] > 0.1
           and r["private_singletons"] >= 20]
    if dam:
        flags.append(f"{len(dam)} old specimen(s) show excess C>T/G>A among private singletons (>10 points above the "
                     "modern median), consistent with DNA damage: " + ", ".join(r["sample"] for r in dam[:8])
                     + (". --transversions_only is on, so the main analyses already exclude these changes."
                        if a.transversions_only else ". Rerun with --transversions_only and compare."))

    def wtsv(path, rows_):
        with open(path, "w") as fh:
            if not rows_:
                return
            cols = list(rows_[0])
            fh.write("\t".join(cols) + "\n")
            for r in rows_:
                fh.write("\t".join(f"{r[c]:.6g}" if isinstance(r[c], float) else str(r[c]) for c in cols) + "\n")
    wtsv(a.out + "_populations.tsv", rows)
    wtsv(a.out + "_psi.tsv", psi_rows)
    wtsv(a.out + "_samples.tsv", srows)
    wtsv(a.out + "_specimens.tsv", spec_rows)
    summ = {"version": VERSION, "threshold_year": a.threshold_year, "n_old": len(old),
            "n_unknown_year": sum(1 for s, p in pm.items() if p != a.outgroup and years.get(s) is None),
            "old_samples": sorted(old), "flags": flags,
            "modern_singleton_ct_ga_median": base, "per_specimen": spec_summary,
            "conclusion": (f"No ingroup specimens were collected before {a.threshold_year}; nothing to compare."
                           if not old else
                           "Statistics are robust to excluding old specimens." if not flags else
                           f"{len(flags)} statistic(s) change when old specimens are excluded — see flags.")}
    with open(a.out + "_summary.json", "w") as fh:
        json.dump(summ, fh, indent=2)
    print(summ["conclusion"])
    for f in flags:
        print(" -", f)


if __name__ == "__main__":
    main()
