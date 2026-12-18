#!/usr/bin/env python3
"""
demorigin_tools.py — data preparation and origin-inference utilities for the
demorigin Nextflow pipeline.

Subcommands
-----------
  sfs        Build a (projected) joint SFS in dadi/moments .fs format for an
             ordered set of populations (input to GADMA).
  psi        Directionality index psi (Peter & Slatkin 2013, Evolution 67:3274)
             for every population pair, plus a TDOA grid search for the origin
             of a range expansion, with block-bootstrap uncertainty.
  diversity  Per-population expected heterozygosity and a grid search for the
             location whose distance best explains the decline in diversity
             (serial-founder-effect cline; Ramachandran et al. 2005, PNAS).

Works for haploid, diploid or mixed-ploidy VCFs: allele counts are taken
directly from GT fields, so "sample size" is always in chromosomes.

Ancestral (derived-allele) polarisation, required for an unfolded SFS and for
psi, is chosen with --ancestral:
  outgroup  the allele fixed in all called outgroup samples (--outgroup POP)
  aa        the INFO/AA field
  ref       assume REF is ancestral (biased if the reference is an ingroup isolate)
  none      unpolarised -> folded SFS; psi unavailable
"""
import argparse
import csv
import json
import math
import os
import sys
from collections import Counter
from functools import lru_cache

import numpy as np

from demorigin_version import VERSION  # noqa: E402,F401  (single source of the version)
from demorigin_io import open_any, read_popmap  # noqa: E402
EARTH_R = 6371.0088


# --------------------------------------------------------------------------- #
# I/O
# --------------------------------------------------------------------------- #
def read_coords(path):
    import csv
    coords = {}
    with open(path) as fh:
        rdr = csv.DictReader(fh)
        cols = {c.lower(): c for c in rdr.fieldnames}
        for need in ("population", "latitude", "longitude"):
            if need not in cols:
                sys.exit(f"pop_coords must have columns population,latitude,longitude (missing {need})")
        for r in rdr:
            coords[r[cols["population"]].strip()] = (
                float(r[cols["latitude"]]), float(r[cols["longitude"]]))
    return coords


def load_counts(vcf, popmap, pops, ancestral="none", outgroup=None, ploidy="auto"):
    """Return dict with per-pop arrays: alt/derived counts (d) and called
    chromosomes (n), plus chrom/pos arrays. Only biallelic SNPs are used."""
    pop_idx = {p: [] for p in pops}
    out_idx = []
    samples = None
    d = {p: [] for p in pops}
    n = {p: [] for p in pops}
    chrom, pos, refs, alts = [], [], [], []
    stats = Counter()
    snp_subsample = 1.0
    with open_any(vcf) as fh:
        for line in fh:
            if line.startswith("##"):
                # SNP-only filters upstream (thinning, transversions-only) removed this share of SNPs but no
                # invariant sites (BCFTOOLS_FILTER records it); the effective callable length shrinks with it
                if line.startswith("##demorigin_snp_subsample="):
                    try:
                        snp_subsample = float(line.strip().split("=", 1)[1])
                    except ValueError:
                        pass
                continue
            if line.startswith("#CHROM"):
                samples = line.rstrip("\n").split("\t")[9:]
                for i, s in enumerate(samples):
                    p = popmap.get(s)
                    if outgroup is not None and p == outgroup:
                        out_idx.append(i)      # used for polarisation ...
                    if p in pop_idx:
                        pop_idx[p].append(i)   # ... and/or as an analysed population
                missing = [p for p in pops if not pop_idx[p]]
                if missing:
                    sys.exit(f"No VCF samples assigned to population(s): {missing}")
                if ancestral == "outgroup" and not out_idx:
                    sys.exit(f"--ancestral outgroup but no samples of population {outgroup!r} in VCF")
                continue
            f = line.rstrip("\n").split("\t")
            stats["sites"] += 1
            ref, alt = f[3], f[4]
            if len(ref) != 1 or len(alt) != 1 or alt in (".", "*"):
                stats["skip_not_biallelic_snp"] += 1
                continue
            fmt = f[8].split(":")
            try:
                gti = fmt.index("GT")
            except ValueError:
                stats["skip_no_gt"] += 1
                continue
            gts = f[9:]

            def ac(idx):
                a = c = 0
                for i in idx:
                    als = gts[i].split(":")[gti].replace("|", "/").split("/")
                    if ploidy == "1":
                        # haploid organism (possibly called as diploid): one chromosome per
                        # sample; heterozygous or partly missing calls are treated as missing
                        if len(set(als)) == 1 and als[0] in ("0", "1"):
                            c += 1
                            a += als[0] == "1"
                        continue
                    for al in als:
                        if al == "0":
                            c += 1
                        elif al == "1":
                            c += 1
                            a += 1
                return a, c

            flip = False
            if ancestral == "outgroup":
                a, c = ac(out_idx)
                if c == 0 or (0 < a < c):
                    stats["skip_outgroup_uninformative"] += 1
                    continue
                flip = (a == c)  # outgroup carries ALT -> ALT is ancestral
            elif ancestral == "aa":
                info = dict(kv.split("=", 1) for kv in f[7].split(";") if "=" in kv)
                aa = info.get("AA", ".").upper()
                if aa == ref.upper():
                    flip = False
                elif aa == alt.upper():
                    flip = True
                else:
                    stats["skip_no_aa"] += 1
                    continue
            row_d, row_n = [], []
            for p in pops:
                a, c = ac(pop_idx[p])
                row_d.append(c - a if flip else a)
                row_n.append(c)
            tot_d, tot_n = sum(row_d), sum(row_n)
            if tot_n == 0 or (ancestral == "none" and (tot_d == 0 or tot_d == tot_n)):
                stats["skip_monomorphic_in_ingroup"] += 1
                continue
            if ancestral != "none" and tot_d == 0:
                stats["skip_no_derived_in_ingroup"] += 1
                continue
            for p, a, c in zip(pops, row_d, row_n):
                d[p].append(a)
                n[p].append(c)
            chrom.append(f[0])
            pos.append(int(f[1]))
            refs.append(ref.upper())
            alts.append(alt.upper())
            stats["used"] += 1
    if samples is None:
        sys.exit("VCF has no #CHROM header line")
    return {
        "d": {p: np.asarray(v, dtype=np.int32) for p, v in d.items()},
        "n": {p: np.asarray(v, dtype=np.int32) for p, v in n.items()},
        "max_n": {p: 0 if not len(n[p]) else int(np.max(n[p])) for p in pops},
        "chrom": np.asarray(chrom),
        "pos": np.asarray(pos),
        "ref": np.asarray(refs),
        "alt": np.asarray(alts),
        "stats": dict(stats),
        "n_samples": {p: len(pop_idx[p]) for p in pops},
        "snp_subsample": snp_subsample,
    }


TRANSITION_PAIRS = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}


def transversion_mask(data):
    """True for transversion SNPs; all False if alleles are not real bases (e.g. simulated 0/1)."""
    return np.array([(r in "ACGT" and a in "ACGT" and (r, a) not in TRANSITION_PAIRS)
                     for r, a in zip(data["ref"], data["alt"])], dtype=bool)


def subset_sites(data, mask):
    """Copy of a load_counts() result restricted to the sites in mask."""
    out = dict(data)
    out["d"] = {p: v[mask] for p, v in data["d"].items()}
    out["n"] = {p: v[mask] for p, v in data["n"].items()}
    for k in ("chrom", "pos", "ref", "alt"):
        out[k] = data[k][mask]
    return out


@lru_cache(maxsize=None)
def hyper_vec(N, K, m):
    """P(k derived in a sample of m drawn without replacement from N with K derived)."""
    denom = math.comb(N, m)
    return np.array([math.comb(K, k) * math.comb(N - K, m - k) / denom for k in range(m + 1)])


# --------------------------------------------------------------------------- #
# SFS
# --------------------------------------------------------------------------- #
def auto_projection(nvec):
    """easySFS-style heuristic: projection that maximises (proj * fraction of
    sites with >= proj called chromosomes)."""
    if len(nvec) == 0:
        return 2
    mx = int(nvec.max())
    best, best_score = 2, -1
    for m in range(2, mx + 1):
        score = m * float(np.mean(nvec >= m))
        if score > best_score:
            best, best_score = m, score
    return best


def write_fs(fs, pops, folded, path):
    """Write a spectrum in dadi/moments .fs format (moments if available)."""
    try:
        import moments
        sp = moments.Spectrum(fs, pop_ids=pops)
        if folded:
            sp = sp.fold()
        sp.to_file(path)
        return
    except ImportError:
        pass
    proj = [d - 1 for d in fs.shape]
    mask = np.zeros(fs.shape, int)
    mask.flat[0] = 1
    mask.flat[-1] = 1
    if folded:
        tot = sum(proj)
        idx = np.indices(fs.shape).sum(axis=0)
        fs = fs + np.where(idx < tot / 2, fs[tuple(slice(None, None, -1) for _ in proj)], 0)
        mask[idx > tot / 2] = 1
    with open(path, "w") as fh:
        fh.write(" ".join(str(m + 1) for m in proj) + (" folded " if folded else " unfolded ")
                 + " ".join(f'"{p}"' for p in pops) + "\n")
        fh.write(" ".join(repr(float(x)) for x in fs.flat) + "\n")
        fh.write(" ".join(str(x) for x in mask.flat) + "\n")


def cmd_sfs(a):
    pm = read_popmap(a.popmap)
    pops = a.pops.split(",")
    data = load_counts(a.vcf, pm, pops, a.ancestral, a.outgroup, a.ploidy)
    if a.projections and a.projections != "auto":
        proj = [int(x) for x in a.projections.split(",")]
        if len(proj) != len(pops):
            sys.exit("--projections must have one value per population")
    else:
        proj = [auto_projection(data["n"][p]) for p in pops]
    ok = np.ones(len(data["pos"]), bool)
    for p, m in zip(pops, proj):
        ok &= data["n"][p] >= m
    # genomic blocks (chromosome, position // block_bp) for the block bootstrap
    blk_keys = list(zip(data["chrom"][ok].tolist(), (data["pos"][ok] // a.block_bp).tolist()))
    blk_index = {k: i for i, k in enumerate(dict.fromkeys(blk_keys))}
    blk = np.array([blk_index[k] for k in blk_keys], dtype=int)
    site_keys = list(zip(*[tuple(zip(data["n"][p][ok].tolist(), data["d"][p][ok].tolist())) for p in pops])) \
        if ok.any() else []
    shape = [m + 1 for m in proj]
    block_fs = np.zeros([len(blk_index)] + shape)
    cache = {}
    for b_i, key in zip(blk, site_keys):
        arr = cache.get(key)
        if arr is None:
            arr = None
            for (N, K), m in zip(key, proj):
                v = hyper_vec(N, K, m)
                arr = v if arr is None else np.multiply.outer(arr, v)
            cache[key] = arr
        block_fs[b_i] += arr
    fs = block_fs.sum(0)
    folded = a.ancestral == "none"
    write_fs(fs, pops, folded, a.out + ".fs")
    nb = len(blk_index)
    if a.bootstrap > 0:
        os.makedirs(a.out + "_bootstrap", exist_ok=True)
        rng = np.random.default_rng(a.seed)
        for r in range(a.bootstrap):
            idx = rng.integers(0, nb, nb)
            write_fs(block_fs[idx].sum(0), pops, folded, os.path.join(a.out + "_bootstrap", f"boot_{r:03d}.fs"))
    # Fraction of the callable genome this spectrum represents (applied to --callable_length so every
    # population set shares one time scale): sites lost to polarisation, and sites lost to this set's
    # projection, would have been lost at invariant positions too. Sites monomorphic within the set are
    # kept (they are its invariant sites), so only the two filters enter.
    st = data["stats"]
    base = st["sites"] - st.get("skip_not_biallelic_snp", 0) - st.get("skip_no_gt", 0)
    polarised = base - st.get("skip_outgroup_uninformative", 0) - st.get("skip_no_aa", 0)
    # SNP-only filters (thinning, transversions-only) are kept apart in snp_subsample: they matter only for
    # absolute units (GADMA module), and one shared factor does not change relative units across sets
    snp_sub = data.get("snp_subsample", 1.0)
    site_fraction = (polarised / base if base else 1.0) * (ok.sum() / st["used"] if st["used"] else 0.0)
    info = {
        "pops": pops, "projections": proj, "folded": folded,
        "ancestral": a.ancestral, "sites_used": int(ok.sum()),
        "site_fraction": float(site_fraction),
        "snp_subsample": float(snp_sub),
        "site_fraction_parts": {"polarised": float(polarised / base) if base else 1.0,
                                "pass_projection": float(ok.sum() / st["used"]) if st["used"] else 0.0,
                                "snp_subsample": float(snp_sub)},
        "segregating_in_projection": float(fs.sum() - fs.flat[0] - (0 if folded else fs.flat[-1])),
        "bootstrap_replicates": a.bootstrap, "bootstrap_blocks": nb, "block_bp": a.block_bp,
        "max_chromosomes": data["max_n"], "n_samples": data["n_samples"],
        "parse_stats": data["stats"], "version": VERSION,
    }
    if a.bootstrap > 0 and nb < 30:
        info["warning"] = (f"only {nb} genomic blocks for the bootstrap; reduce --block-bp "
                           "(confidence intervals will be unreliable with few blocks)")
    with open(a.out + ".json", "w") as fh:
        json.dump(info, fh, indent=2)
    print(json.dumps({k: info[k] for k in ("pops", "projections", "sites_used", "bootstrap_blocks")}))


# --------------------------------------------------------------------------- #
# geography helpers
# --------------------------------------------------------------------------- #
def haversine(lat1, lon1, lat2, lon2):
    lat1, lon1, lat2, lon2 = map(np.radians, (lat1, lon1, lat2, lon2))
    h = np.sin((lat2 - lat1) / 2) ** 2 + np.cos(lat1) * np.cos(lat2) * np.sin((lon2 - lon1) / 2) ** 2
    return 2 * EARTH_R * np.arcsin(np.sqrt(np.clip(h, 0, 1)))


def wrap_lon(x):
    """Longitude(s) into [-180, 180)."""
    return (np.asarray(x, float) + 180.0) % 360.0 - 180.0


def lon_arc(lons):
    """The shortest arc of longitude holding every point: (west, east), west in [-180, 180), east >= west and
    possibly > 180 when the arc crosses the antimeridian (Fiji at 178 E and the Americas: west 178, east 260)."""
    v = np.sort(np.asarray(lons, float) % 360.0)
    if v.size == 0:
        return -180.0, 180.0
    gaps = np.diff(np.concatenate([v, [v[0] + 360.0]]))
    k = int(np.argmax(gaps))                  # the largest empty stretch lies between v[k] and the next point
    west = v[(k + 1) % v.size]
    east = west + (360.0 - gaps[k])
    w = float(wrap_lon(west))
    return w, w + (east - west)


def make_grid(coords, pops, step, margin):
    """Candidate origins: a lat/lon grid around the populations, `margin` degrees beyond them. Longitudes
    follow the shortest arc holding the populations, so a set spanning the Pacific gets a grid over the
    Pacific rather than the long way round; longitudes are returned in [-180, 180)."""
    lats = [coords[p][0] for p in pops]
    west, east = lon_arc([coords[p][1] for p in pops])
    la = np.arange(max(-90, min(lats) - margin), min(90, max(lats) + margin) + 1e-9, step)
    if (east - west) + 2 * margin >= 360 - step:
        lo = np.arange(-180, 180 - 1e-9, step)            # the whole circle, each meridian once
    else:
        lo = wrap_lon(np.arange(west - margin, east + margin + 1e-9, step))
    G_lat, G_lon = np.meshgrid(la, lo, indexing="ij")
    return G_lat.ravel(), G_lon.ravel()


def on_edge(glat, glon, k):
    """Grid point k on the grid's border (an optimum there may lie beyond the searched area)."""
    if glat[k] in (glat.min(), glat.max()):
        return True
    ulon = np.unique(glon)
    if ulon.size < 2:
        return True
    west, east = lon_arc(ulon)
    step = float(np.min(np.diff(np.sort(ulon))))
    if east - west >= 360 - 1.5 * step:            # the whole circle: no east or west border
        return False
    rel = float(wrap_lon(glon[k] - west)) % 360.0
    return bool(rel < 1e-6 or abs(rel - (east - west)) < 1e-6)


def grid_search(coords, pops, step, margin, margin_max, best_of):
    """Search a grid around the populations; while the best point lies on the grid's edge, double the margin
    (up to margin_max degrees; the step grows with it so the grid stays a similar size) and search again.
    best_of(glat, glon, D) returns the index of the best grid point.
    Returns glat, glon, D, best and {margin_used, step_used, widenings, on_grid_edge}."""
    m, st, n = float(margin), float(step), 0
    while True:
        glat, glon = make_grid(coords, pops, st, m)
        D = dist_matrix(glat, glon, coords, pops)
        best = best_of(glat, glon, D)
        edge = bool(on_edge(glat, glon, best))
        if not edge or not margin_max or m >= margin_max:
            break
        m = min(2 * m, float(margin_max))
        st = float(step) * max(1.0, m / (2 * float(margin)))
        n += 1
    return glat, glon, D, best, {"margin_used": m, "step_used": st, "widenings": n, "on_grid_edge": edge}


def dist_matrix(glat, glon, coords, pops):
    """grid points x pops distance (km)."""
    return np.stack([haversine(glat, glon, coords[p][0], coords[p][1]) for p in pops], axis=1)


# --------------------------------------------------------------------------- #
# psi
# --------------------------------------------------------------------------- #
def psi_site_terms(Ni, Ki, Nj, Kj, m):
    """Expected contribution of one site to numerator/denominator of psi_ij
    after hypergeometric down-sampling to m chromosomes in each pop."""
    pi = hyper_vec(int(Ni), int(Ki), m)
    pj = hyper_vec(int(Nj), int(Kj), m)
    k = np.arange(m + 1)
    joint = np.outer(pi, pj)
    joint[0, :] = 0
    joint[:, 0] = 0
    joint[m, m] = 0
    den = joint.sum()
    num = (joint * (k[:, None] - k[None, :])).sum()
    return num, den


def tdoa_fit(psi_vec, pairs, D):
    """For every grid point: least-squares fit psi_ij = v*(d_i - d_j), v >= 0.
    Returns SSR per grid point and fitted v."""
    I = np.array([p[0] for p in pairs])
    J = np.array([p[1] for p in pairs])
    X = D[:, I] - D[:, J]                     # grid x pairs
    sxx = (X * X).sum(1)
    v = np.where(sxx > 0, (X * psi_vec[None, :]).sum(1) / np.maximum(sxx, 1e-300), 0)
    v = np.clip(v, 0, None)
    ssr = ((psi_vec[None, :] - v[:, None] * X) ** 2).sum(1)
    return ssr, v


def read_sample_coords(path):
    """sample,latitude,longitude (CSV or TSV; extra columns ignored)."""
    import csv
    with open(path) as fh:
        head = fh.readline()
        delim = "\t" if "\t" in head else ","
        fh.seek(0)
        rdr = csv.DictReader(fh, delimiter=delim)
        cols = {c.lower().strip(): c for c in rdr.fieldnames}
        sc = cols.get("sample") or cols.get("sample_name")
        la = cols.get("latitude") or cols.get("lat")
        lo = cols.get("longitude") or cols.get("lon")
        if not (sc and la and lo):
            sys.exit("sample coordinates need columns sample,latitude,longitude")
        out = {}
        for r in rdr:
            try:
                out[r[sc].strip()] = (float(r[la]), float(r[lo]))
            except (ValueError, TypeError):
                continue
    return out


def make_blocks(data, block_bp):
    """Genomic blocks for the block bootstrap: (contig, position // block_bp). Blocks of fixed length,
    not of a fixed SNP count, so the resampling unit spans the same stretch of genome (and of linkage)
    whatever the SNP density."""
    keys = list(zip(data["chrom"].tolist(), (np.asarray(data["pos"]) // int(block_bp)).tolist()))
    index = {k: i for i, k in enumerate(dict.fromkeys(keys))}
    return np.array([index[k] for k in keys], dtype=int), max(1, len(index))


def psi_blocks(data, units, m, block, nblocks):
    """Per-block numerator/denominator of psi for every pair of units."""
    pairs = [(i, j) for i in range(len(units)) for j in range(i + 1, len(units))]
    NUM = np.zeros((nblocks, len(pairs)))
    DEN = np.zeros((nblocks, len(pairs)))
    cache = {}
    for pk, (i, j) in enumerate(pairs):
        ni, di = data["n"][units[i]], data["d"][units[i]]
        nj, dj = data["n"][units[j]], data["d"][units[j]]
        ok = (ni >= m) & (nj >= m) & ((di > 0) | (dj > 0))
        for s in np.nonzero(ok)[0]:
            key = (ni[s], di[s], nj[s], dj[s])
            if key not in cache:
                cache[key] = psi_site_terms(*key, m)
            nu, de = cache[key]
            NUM[block[s], pk] += nu
            DEN[block[s], pk] += de
    return pairs, NUM, DEN


def run_tdoa(units, coords, pairs, NUM, DEN, m, a, tag):
    """TDOA grid search over the units that have coordinates."""
    t_units = [u for u in units if u in coords]
    keep = [k for k, (i, j) in enumerate(pairs) if units[i] in coords and units[j] in coords]
    t_pairs = [(t_units.index(units[pairs[k][0]]), t_units.index(units[pairs[k][1]])) for k in keep]
    nb = NUM.shape[0]
    psi = NUM[:, keep].sum(0) / np.maximum(DEN[:, keep].sum(0), 1e-300) / m
    glat, glon, D, best, gi = grid_search(coords, t_units, a.grid_step, a.grid_margin,
                                          getattr(a, "grid_margin_max", 0),
                                          lambda gl, go, D_: int(np.argmin(tdoa_fit(psi, t_pairs, D_)[0])))
    ssr, v = tdoa_fit(psi, t_pairs, D)
    rng = np.random.default_rng(a.seed)
    boots, n_edge = [], 0
    for r in range(a.bootstrap):
        idx = rng.integers(0, nb, nb)
        pb = NUM[idx][:, keep].sum(0) / np.maximum(DEN[idx][:, keep].sum(0), 1e-300) / m
        s_b, _ = tdoa_fit(pb, t_pairs, D)
        k = int(np.argmin(s_b))
        n_edge += bool(on_edge(glat, glon, k))
        boots.append((r, float(glat[k]), float(glon[k])))
    rel = ssr / ssr.min() if ssr.min() > 0 else ssr
    with open(f"{a.out}{tag}_grid.tsv", "w") as fh:
        fh.write("latitude\tlongitude\tssr\trel_ssr\tv\n")
        for k in range(len(glat)):
            fh.write(f"{glat[k]:.4f}\t{glon[k]:.4f}\t{ssr[k]:.6g}\t{rel[k]:.6g}\t{v[k]:.6g}\n")
    with open(f"{a.out}{tag}_bootstrap.tsv", "w") as fh:
        fh.write("replicate\tlatitude\tlongitude\n")
        for r, la, lo in boots:
            fh.write(f"{r}\t{la:.4f}\t{lo:.4f}\n")
    ci = _ci(boots)
    if ci is not None:
        ci["bootstrap_on_grid_edge"] = n_edge / max(len(boots), 1)
    return {"latitude": float(glat[best]), "longitude": float(glon[best]), "ssr": float(ssr[best]),
            "v": float(v[best]), "on_grid_edge": gi["on_grid_edge"], "grid_margin_used": gi["margin_used"],
            "grid_step_used": gi["step_used"], "grid_widenings": gi["widenings"],
            "units": t_units, "pairs_used": len(keep)}, ci


def write_pairs(path, units, pairs, NUM, DEN, m, coords, tdoa_units, a, extra_cols=None):
    psi = NUM.sum(0) / np.maximum(DEN.sum(0), 1e-300) / m
    rng = np.random.default_rng(a.seed + 1)
    nb = NUM.shape[0]
    boots = []
    for _ in range(max(a.bootstrap, 2)):
        idx = rng.integers(0, nb, nb)
        boots.append(NUM[idx].sum(0) / np.maximum(DEN[idx].sum(0), 1e-300) / m)
    se = np.array(boots).std(0, ddof=1)
    with open(path, "w") as fh:
        fh.write("pop_i\tpop_j\tpsi\tse_boot\tz\tsites_den\tdist_km\tin_tdoa\n")
        for pk, (i, j) in enumerate(pairs):
            ui, uj = units[i], units[j]
            dkm = f"{haversine(*coords[ui], *coords[uj]):.1f}" if ui in coords and uj in coords else "NA"
            z = psi[pk] / se[pk] if np.isfinite(se[pk]) and se[pk] > 0 else float("nan")
            fh.write(f"{ui}\t{uj}\t{psi[pk]:.6g}\t{se[pk]:.4g}\t{z:.4g}\t{DEN[:, pk].sum():.1f}\t{dkm}\t"
                     f"{'yes' if ui in tdoa_units and uj in tdoa_units else 'no'}\n")
    order = {}
    for p in range(len(units)):
        vals = [(psi[k] if i == p else -psi[k]) for k, (i, j) in enumerate(pairs) if p in (i, j)]
        order[units[p]] = float(np.mean(vals)) if vals else float("nan")
    return dict(sorted(order.items(), key=lambda x: x[1]))


def cmd_psi(a):
    """psi for ALL ingroup populations (direction does not need geography);
    TDOA origin search only over --origin-pops (where gradual spread is plausible).
    With --sample-coords, also a per-specimen analysis within --origin-pops."""
    if a.ancestral == "none":
        sys.exit("psi requires polarised (ancestral/derived) alleles; set --ancestral outgroup|aa|ref")
    pm = read_popmap(a.popmap)
    coords = read_coords(a.coords)
    pops = [p for p in dict.fromkeys(pm.values()) if p != a.outgroup]
    origin_pops = [p.strip() for p in a.origin_pops.split(",")] if a.origin_pops else pops
    bad = [p for p in origin_pops if p not in pops]
    if bad:
        sys.exit(f"--origin-pops not in popmap: {bad}")
    m = a.n
    summary = {"method": "psi + TDOA (Peter & Slatkin 2013)", "ancestral": a.ancestral,
               "downsample_n": m, "bootstrap": a.bootstrap, "origin_pops": origin_pops,
               "interpretation": "psi_ij > 0 => derived alleles at higher frequency in i => i farther "
                                 "from the source. psi is computed for all populations (direction does not "
                                 "need geography); the TDOA location search uses only origin_pops.",
               "version": VERSION}

    # ---- population level
    data = load_counts(a.vcf, pm, pops, a.ancestral, a.outgroup, a.ploidy)
    block, nblocks = make_blocks(data, a.block_bp)
    pairs, NUM, DEN = psi_blocks(data, pops, m, block, nblocks)
    t_units = [p for p in origin_pops if p in coords]
    summary["mean_signed_psi"] = write_pairs(a.out + "_pairs.tsv", pops, pairs, NUM, DEN, m, coords, t_units, a)
    summary.update({"snps_used": len(data["pos"]), "blocks": nblocks, "populations": pops,
                    "parse_stats": data["stats"]})
    sel = [k for k, (i, j) in enumerate(pairs) if pops[i] in origin_pops and pops[j] in origin_pops]
    if len(t_units) >= 3:
        sub_units = [p for p in pops if p in origin_pops]
        idx = {p: k for k, p in enumerate(sub_units)}
        sub_pairs = [(idx[pops[pairs[k][0]]], idx[pops[pairs[k][1]]]) for k in sel]
        summary["origin"], summary["bootstrap_origin_95ci"] = run_tdoa(
            sub_units, coords, sub_pairs, NUM[:, sel], DEN[:, sel], m, a, "")
    else:
        print(f"WARNING: TDOA needs >= 3 origin populations with coordinates (have {t_units})", file=sys.stderr)

    # ---- per specimen
    if a.sample_coords:
        sc = read_sample_coords(a.sample_coords)
        samples = [s for s, p in pm.items() if p in origin_pops and s in sc]
        pm_s = {s: s for s in samples}
        if a.outgroup:
            pm_s.update({s: a.outgroup for s, p in pm.items() if p == a.outgroup})
        dat_s = load_counts(a.vcf, pm_s, samples, a.ancestral, a.outgroup, a.ploidy)
        units = [s for s in samples if dat_s["max_n"][s] >= m]
        dropped = [s for s in samples if s not in units]
        if dropped:
            print(f"WARNING: {len(dropped)} specimen(s) have < {m} chromosomes (e.g. haploid) and are "
                  f"excluded from per-specimen psi: {dropped[:8]}", file=sys.stderr)
        if len(units) >= 3:
            block_s, nb_s = make_blocks(dat_s, a.block_bp)
            pairs_s, NUM_s, DEN_s = psi_blocks(dat_s, units, m, block_s, nb_s)
            mps = write_pairs(a.out + "_specimen_pairs.tsv", units, pairs_s, NUM_s, DEN_s, m, sc, units, a)
            org, ci = run_tdoa(units, sc, pairs_s, NUM_s, DEN_s, m, a, "_specimen")
            with open(a.out + "_specimen_points.tsv", "w") as fh:
                fh.write("sample\tpopulation\tlatitude\tlongitude\tmean_signed_psi\n")
                for s in units:
                    fh.write(f"{s}\t{pm[s]}\t{sc[s][0]}\t{sc[s][1]}\t{mps[s]:.5g}\n")
            org.pop("units")
            summary["specimen"] = {"origin": org, "bootstrap_origin_95ci": ci, "n_specimens": len(units),
                                   "excluded_low_ploidy": dropped,
                                   "closest_to_origin": list(mps)[:5]}
        else:
            print("WARNING: fewer than 3 usable specimens for per-specimen psi", file=sys.stderr)

    with open(a.out + "_summary.json", "w") as fh:
        json.dump(summary, fh, indent=2)
    print(json.dumps({k: summary.get(k) for k in ("origin", "specimen")}, indent=1, default=str))


def _ci(boots):
    """Central 95% of the bootstrap origins. Longitudes are taken relative to their circular mean, so an
    interval across the antimeridian stays narrow; it is reported as [west, east] in [-180, 180), and west
    is then numerically larger than east."""
    if not boots:
        return None
    la = np.array([b[1] for b in boots])
    lo = np.array([b[2] for b in boots])
    r = np.radians(lo)
    c = math.degrees(math.atan2(np.sin(r).mean(), np.cos(r).mean()))
    rel = wrap_lon(lo - c)
    out = {"lat": [float(np.percentile(la, 2.5)), float(np.percentile(la, 97.5))],
           "lon": [float(wrap_lon(c + np.percentile(rel, 2.5))), float(wrap_lon(c + np.percentile(rel, 97.5)))]}
    # every replicate on one grid point: not a precise estimate, a point the grid cannot move off (usually its
    # edge or corner). Reported as such, not as an interval.
    out["degenerate"] = bool(out["lat"][0] == out["lat"][1] and out["lon"][0] == out["lon"][1])
    return out


# --------------------------------------------------------------------------- #
# diversity, Tajima's D, and the diversity cline
# --------------------------------------------------------------------------- #
def sfs_stats(nvec, dvec, proj):
    """Project one population to `proj` chromosomes and return (S, pi, thetaW, D)
    computed from the expected projected SFS (sites with < proj calls dropped)."""
    ok = nvec >= proj
    xi = np.zeros(proj + 1)
    for (N, K), c in Counter(zip(nvec[ok].tolist(), dvec[ok].tolist())).items():
        xi += c * hyper_vec(N, K, proj)
    n = proj
    k = np.arange(n + 1)
    S = xi[1:n].sum()
    pi = (xi * k * (n - k)).sum() / (n * (n - 1) / 2)
    a1 = (1.0 / np.arange(1, n)).sum()
    a2 = (1.0 / np.arange(1, n) ** 2).sum()
    b1 = (n + 1) / (3 * (n - 1))
    b2 = 2 * (n * n + n + 3) / (9 * n * (n - 1))
    c1 = b1 - 1 / a1
    c2 = b2 - (n + 2) / (a1 * n) + a2 / a1 ** 2
    e1, e2 = c1 / a1, c2 / (a1 ** 2 + a2)
    tw = S / a1
    var = e1 * S + e2 * S * (S - 1)
    D = (pi - tw) / np.sqrt(var) if var > 0 else float("nan")
    return float(S), float(pi), float(tw), float(D), int(ok.sum())


def cline_r(D, y):
    """Pearson r between distance from each grid point and diversity, and the slope."""
    Dc = D - D.mean(1, keepdims=True)
    yc = y - y.mean()
    r = (Dc * yc).sum(1) / np.sqrt((Dc ** 2).sum(1) * (yc ** 2).sum() + 1e-300)
    slope = (Dc * yc).sum(1) / np.maximum((Dc ** 2).sum(1), 1e-300)
    return r, slope


def cline_uncertainty(D, y, glat, glon, pops_c, coords, per_block, stat, best, a, out=None):
    """How well the cline places the origin.

    * block bootstrap: genomic blocks are resampled and each population's diversity recomputed (He: mean
      over the resampled SNPs; pi per callable bp: the point value scaled by the resampled share of its
      per-SNP diversity, the blocks being of equal genomic length); the origin is re-found each time;
    * permutation test: the diversity values are shuffled among the populations (all orderings when
      there are at most 6, else 999 random ones): p = share of orderings whose best r is at least as negative as observed.
      With few populations any arrangement finds some grid point with a strong r, so r alone overstates
      the evidence;
    * leave-one-population-out: the origin without each population, and how far it moves."""
    import itertools
    res = {"r_best": float(cline_r(D, y)[0][best])}
    k = len(pops_c)
    obs = res["r_best"]
    # permutation test
    exhaustive = k <= 6
    prng = np.random.default_rng(a.seed + 7)
    perms = (list(itertools.permutations(range(k))) if exhaustive else
             [tuple(range(k))] + [tuple(prng.permutation(k)) for _ in range(999)])
    rmin = np.array([cline_r(D, y[list(pm)])[0].min() for pm in perms])
    res["permutation_p"] = float(np.mean(rmin <= obs + 1e-12))
    res["permutations"] = len(perms)
    res["permutation_exhaustive"] = exhaustive
    res["permutation_min_p"] = 1 / len(perms)
    # block bootstrap
    rng = np.random.default_rng(a.seed)
    nb = len(next(iter(per_block.values()))[0]) if per_block else 0
    boots, n_edge = [], 0
    if a.bootstrap > 0 and nb >= 2:
        tot = {p: per_block[p][0].sum() for p in pops_c}
        for b in range(a.bootstrap):
            idx = rng.integers(0, nb, nb)
            yb = []
            for p, yv in zip(pops_c, y):
                hs, ns = per_block[p][0][idx].sum(), per_block[p][1][idx].sum()
                if stat == "He_snp_mean":
                    yb.append(hs / ns if ns else np.nan)
                else:
                    yb.append(yv * hs / tot[p] if tot[p] else np.nan)
            yb = np.array(yb)
            if not np.all(np.isfinite(yb)):
                continue
            kk = int(np.argmin(cline_r(D, yb)[0]))
            n_edge += bool(on_edge(glat, glon, kk))
            boots.append((b, float(glat[kk]), float(glon[kk])))
    res["bootstrap_replicates"] = len(boots)
    res["bootstrap_blocks"] = nb
    res["bootstrap_origin_95ci"] = _ci(boots)
    if res["bootstrap_origin_95ci"] is not None:
        res["bootstrap_origin_95ci"]["bootstrap_on_grid_edge"] = n_edge / max(len(boots), 1)
    if boots:
        near = Counter(min(pops_c, key=lambda p: haversine(la, lo, *coords[p])) for _, la, lo in boots)
        best_near = min(pops_c, key=lambda p: haversine(glat[best], glon[best], *coords[p]))
        res["bootstrap_nearest_population"] = dict(near.most_common())
        res["bootstrap_support_nearest"] = near.get(best_near, 0) / len(boots)
        d_km = [haversine(glat[best], glon[best], la, lo) for _, la, lo in boots]
        res["bootstrap_distance_km_median"] = float(np.median(d_km))
        res["bootstrap_distance_km_95"] = float(np.percentile(d_km, 95))
        if out:
            with open(out + "_cline_bootstrap.tsv", "w") as fh:
                fh.write("replicate\tlatitude\tlongitude\n")
                for b, la, lo in boots:
                    fh.write(f"{b}\t{la:.4f}\t{lo:.4f}\n")
    # leave one population out (needs >= 4, so 3 remain)
    loo = []
    if k >= 4:
        for i, p in enumerate(pops_c):
            keep = [j for j in range(k) if j != i]
            rr = cline_r(D[:, keep], y[keep])[0]
            kk = int(np.argmin(rr))
            loo.append({"left_out": p, "latitude": float(glat[kk]), "longitude": float(glon[kk]), "r": float(rr[kk]),
                        "shift_km": float(haversine(glat[best], glon[best], glat[kk], glon[kk])),
                        "nearest_population": min([pops_c[j] for j in keep],
                                                  key=lambda q: haversine(glat[kk], glon[kk], *coords[q]))})
    res["leave_one_out"] = loo
    return res


def cmd_diversity(a):
    pm = read_popmap(a.popmap)
    coords = read_coords(a.coords)
    pops = [p for p in dict.fromkeys(pm.values()) if p != a.outgroup]
    origin_pops = [p.strip() for p in a.origin_pops.split(",")] if a.origin_pops else pops
    data = load_counts(a.vcf, pm, pops, "none", None, a.ploidy)
    H = {}
    block, nblocks = make_blocks(data, a.block_bp) if len(data["pos"]) else (np.zeros(0, int), 1)
    per_block = {}    # population -> (sum of per-site diversity, sites) per genomic block
    for p in pops:
        n = data["n"][p].astype(float)
        dd = data["d"][p].astype(float)
        ok = n >= 2
        q = dd[ok] / n[ok]
        h = n[ok] / (n[ok] - 1) * 2 * q * (1 - q)
        per_block[p] = (np.bincount(block[ok], weights=h, minlength=nblocks),
                        np.bincount(block[ok], minlength=nblocks).astype(float))
        proj = auto_projection(data["n"][p])
        rec = {"He_snp_mean": float(h.mean()) if ok.any() else float("nan"),
               "sites": int(ok.sum()),
               "seg_fraction": float(((dd > 0) & (dd < n))[ok].mean()) if ok.any() else float("nan"),
               "n_samples": data["n_samples"][p], "proj_n": proj}
        if proj >= 4:
            S, pi, tw, D, used = sfs_stats(data["n"][p], data["d"][p], proj)
            rec.update({"segregating_projected": S, "pi_per_snp": pi / max(used, 1),
                        "thetaW_per_snp": tw / max(used, 1), "tajimas_D": D})
        else:
            rec.update({"segregating_projected": float("nan"), "pi_per_snp": float("nan"),
                        "thetaW_per_snp": float("nan"), "tajimas_D": float("nan")})
        H[p] = rec
    # Statistic of the cline: pi per callable bp (variant-calling route) when available for every cline
    # population, otherwise per-SNP expected heterozygosity. Per-SNP values depend on which sites are
    # called in each population, and populations rich in old specimens are called differently.
    per_bp = {}
    if getattr(a, "per_bp", None):
        with open(a.per_bp) as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                try:
                    per_bp[row["population"]] = float(row["pi_per_callable_bp"])
                except (KeyError, ValueError, TypeError):
                    pass
    # Refined populations (--population_refinement) have no row in that table: callable bp are counted per
    # original population. Then every cline population gets the same statistic from this VCF: per-site
    # diversity summed over its SNPs / callable bp of its original region (a subset of a region's samples
    # is callable at least wherever the region is, so this is a close, slightly low bound).
    summary_bp_note = ""
    if getattr(a, "pop_region", None) and any(p not in per_bp for p in pops):
        region = {}
        with open(a.pop_region) as fh:
            for line in fh:
                f = line.split()
                if len(f) >= 2:
                    region[f[0]] = f[1]
        cbp = {}
        if getattr(a, "per_bp", None):
            with open(a.per_bp) as fh:
                for row in csv.DictReader(fh, delimiter="\t"):
                    try:
                        cbp[row["population"]] = float(row["callable_bp"])
                    except (KeyError, ValueError, TypeError):
                        pass
        per_bp = {}
        for p in pops:
            cb = cbp.get(region.get(p, p))
            if cb:
                per_bp[p] = float(per_block[p][0].sum()) / cb
        summary_bp_note = ("refined populations: per-site diversity summed over this VCF's SNPs / callable bp of "
                           "each population's original region")
    for p in pops:
        H[p]["pi_per_callable_bp"] = per_bp.get(p, float("nan"))
    with open(a.out + "_by_pop.tsv", "w") as fh:
        fh.write("population\tlatitude\tlongitude\tHe_snp_mean\tsegregating_fraction\tsites\tn_samples\t"
                 "proj_n\tpi_per_snp\tthetaW_per_snp\ttajimas_D\tin_cline\tpi_per_callable_bp\n")
        for p in pops:
            la, lo = coords.get(p, (float("nan"), float("nan")))
            r = H[p]
            fh.write(f"{p}\t{la}\t{lo}\t{r['He_snp_mean']:.6g}\t{r['seg_fraction']:.6g}\t{r['sites']}\t"
                     f"{r['n_samples']}\t{r['proj_n']}\t{r['pi_per_snp']:.6g}\t{r['thetaW_per_snp']:.6g}\t"
                     f"{r['tajimas_D']:.4g}\t{'yes' if p in origin_pops and p in coords else 'no'}\t"
                     f"{r['pi_per_callable_bp']:.6g}\n")
    summary = {"method": "heterozygosity-distance cline + Tajima's D", "per_pop": H,
               "origin_pops": origin_pops, "version": VERSION,
               "tajimas_D_note": "Computed on SNPs ascertained across all populations, projected to proj_n "
                                 "chromosomes. Recent bottleneck -> D > 0; recent expansion -> D < 0. "
                                 "Use for comparison among populations, not against 0 in absolute terms."}
    pops_c = [p for p in pops if p in origin_pops and p in coords]
    use_bp = bool(pops_c) and all(np.isfinite(per_bp.get(p, float("nan"))) for p in pops_c)
    stat = "pi_per_callable_bp" if use_bp else "He_snp_mean"
    summary["cline_statistic"] = stat
    if summary_bp_note and use_bp:
        summary["cline_statistic_note"] = summary_bp_note
    summary["method"] = ("diversity (π per callable bp)-distance cline + Tajima's D" if use_bp
                         else summary["method"])
    if len(pops_c) >= 3:
        y = np.array([H[p][stat] for p in pops_c])
        glat, glon, D, best, gi = grid_search(coords, pops_c, a.grid_step, a.grid_margin,
                                              getattr(a, "grid_margin_max", 0),
                                              lambda gl, go, D_: int(np.argmin(cline_r(D_, y)[0])))
        r, slope = cline_r(D, y)
        summary["origin_uncertainty"] = cline_uncertainty(
            D, y, glat, glon, pops_c, coords, per_block, stat, best, a, out=a.out)
        with open(a.out + "_grid.tsv", "w") as fh:
            fh.write("latitude\tlongitude\tr\tr2\tslope_per_1000km\n")
            for k in range(len(glat)):
                fh.write(f"{glat[k]:.4f}\t{glon[k]:.4f}\t{r[k]:.6g}\t{r[k]**2:.6g}\t{slope[k]*1000:.6g}\n")
        summary["origin"] = {"latitude": float(glat[best]), "longitude": float(glon[best]),
                             "r": float(r[best]), "r2": float(r[best] ** 2),
                             "slope_per_1000km": float(slope[best] * 1000),
                             "on_grid_edge": gi["on_grid_edge"], "grid_margin_used": gi["margin_used"],
                             "grid_step_used": gi["step_used"], "grid_widenings": gi["widenings"], "units": pops_c}
        summary["note"] = ("Origin = grid point where distance most strongly predicts declining "
                           "diversity (most negative Pearson r), over origin_pops only.")
    with open(a.out + "_summary.json", "w") as fh:
        json.dump(summary, fh, indent=2)
    print(json.dumps(summary.get("origin", {})))


# --------------------------------------------------------------------------- #
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--version", action="version", version=VERSION)
    sub = ap.add_subparsers(dest="cmd", required=True)

    def common(p):
        p.add_argument("--vcf", required=True)
        p.add_argument("--popmap", required=True)
        p.add_argument("--out", required=True, help="output prefix")
        p.add_argument("--ancestral", choices=["outgroup", "aa", "ref", "none"], default="none")
        p.add_argument("--outgroup", default=None)
        p.add_argument("--ploidy", choices=["auto", "1", "2", "haploid", "diploid"], default="auto",
                       help="1 = haploid organism: one chromosome per sample even if GT is diploid-coded")

    s = sub.add_parser("sfs")
    common(s)
    s.add_argument("--pops", required=True, help="comma-separated, in GADMA order (most ancient first)")
    s.add_argument("--projections", default="auto")
    s.add_argument("--bootstrap", type=int, default=0, help="block-bootstrap spectra to write (0 = none)")
    s.add_argument("--block-bp", type=int, default=500000, help="bootstrap block size (bp)")
    s.add_argument("--seed", type=int, default=42)
    s.set_defaults(func=cmd_sfs)

    for name, fn in (("psi", cmd_psi), ("diversity", cmd_diversity)):
        p = sub.add_parser(name)
        common(p)
        p.add_argument("--coords", required=True)
        p.add_argument("--grid-step", type=float, default=0.25)
        p.add_argument("--grid-margin", type=float, default=5.0)
        p.add_argument("--grid-margin-max", type=float, default=40.0,
                       help="widen the grid (doubling the margin, up to this many degrees) while the optimum lies "
                            "on its edge; 0 = never widen")
        p.add_argument("--origin-pops", default=None,
                       help="comma-separated populations for the geographic origin search (default: all)")
        if name == "psi":
            p.add_argument("--n", type=int, default=2, help="down-sample size (chromosomes)")
            p.add_argument("--block-bp", type=int, default=1000000, help="genomic block length for the block bootstrap")
            p.add_argument("--bootstrap", type=int, default=100)
            p.add_argument("--seed", type=int, default=42)
            p.add_argument("--sample-coords", default=None,
                           help="sample,latitude,longitude table -> per-specimen psi within --origin-pops")
        else:
            p.add_argument("--block-bp", type=int, default=1000000, help="genomic block length for the cline bootstrap")
            p.add_argument("--bootstrap", type=int, default=100, help="block-bootstrap replicates of the cline origin")
            p.add_argument("--seed", type=int, default=42)
            p.add_argument("--pop-region", default=None,
                           help="population<TAB>original region: refined populations take their region's callable bp")
            p.add_argument("--per-bp", default=None,
                           help="genotype_qc_populations.tsv: fit the cline on pi per callable bp when every "
                                "cline population has it (counts invariant sites, comparable across coverage)")
        p.set_defaults(func=fn)
    a = ap.parse_args()
    a.ploidy = {"haploid": "1", "diploid": "2"}.get(a.ploidy, a.ploidy)
    a.func(a)


if __name__ == "__main__":
    main()
