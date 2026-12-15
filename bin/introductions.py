#!/usr/bin/env python3
"""
introductions.py — how many separate lineages (introductions) does each region hold?

Two sample-level analyses on the analysis VCF (every SNP; genomic-block resampling handles linkage):

1. Sample tree. Allele-sharing distance between every pair of samples (mean |p_i - p_j| over the sites
   both are called at, p = the sample's own allele frequency: 0, 1/2 or 1; 0 or 1 for haploid samples),
   neighbour joining, rooted on the outgroup samples (midpoint without an outgroup). For each region:
     - clades: the maximal clades holding only that region's samples (ingroup leaves). One clade fits a
       single introduction; k clades need at least k introductions if lineages never moved back out of
       the region (with back-dispersal, fewer gains can explain the tree);
     - the same count on every block-bootstrap tree: P(k >= 2), the share of trees that split the region;
     - split support: the bootstrap support of the best-supported clade that joins some, but not all, of
       the region's samples with samples of another region. This is the evidence that the region is not
       one lineage; a poorly placed sample (much missing data) raises P(k >= 2) but rarely gives a
       well-supported mixed clade.
   Repeated on transversions only (when there are enough), so DNA damage in old specimens cannot drive it.

2. Source of each sample. Outgroup f3(Out; s, P) = shared drift between sample s and region P since the
   outgroup split, for every region (P = s's own region leaves s out). The closest region other than its
   own is the most likely source, and f3(Out; s, A) - f3(Out; s, B) = f4(Out, s; B, A) tests it against the
   next one (z by delete-one-block jackknife). Samples of one region assigned to different sources point
   to introductions from different places; samples closer to another region than to their own are
   flagged.

3. Lineages to date. In a region with at least moderate evidence for more than one lineage, each of its
   clades becomes a lineage (<region>_L1, _L2, ... by size). Its source is the population (a region, or a
   lineage of another split region) that most of its samples share most drift with (outgroup f3 again,
   with the new labels; lineages of the same region are not candidate sources). Lineages with at least
   --lineage-min-samples samples are listed for a two-population GADMA fit (source, lineage), which dates
   the introduction; each lineage also gets the oldest collection year of its samples (--years), a hard
   bound: it cannot have arrived later than that.

Outputs (<out>_...): tree.nwk (support on internal nodes), regions.tsv, clades.tsv, sample_sources.tsv,
lineages.tsv, summary.json, tree.png; with lineages to fit, lineage_popmap.txt (samples relabelled by
lineage) and lineage_sets.txt (one 'source,lineage' per line)
"""
import argparse
import json
import os
import sys
from collections import Counter

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
from demorigin_io import read_years  # noqa: E402
from demorigin_tools import load_counts, make_blocks, read_popmap, subset_sites, transversion_mask  # noqa: E402

from demorigin_version import VERSION  # noqa: E402,F401  (single source of the version)

MIN_TV = 2000          # transversion SNPs needed for the damage-proof repeat
SPLIT_STRONG, SPLIT_MODERATE = 0.95, 0.70


# ----------------------------------------------------------------------------------------------- distances
def block_distance_sums(data, samples, block, nblocks):
    """Per-block numerator and denominator of the allele-sharing distance: (B, S, S) arrays."""
    S, L = len(samples), len(block)
    cls = np.full((S, L), -1, np.int8)                 # -1 missing, 0 / 1 / 2 = no / some / all copies alt
    for i, s in enumerate(samples):
        d, n = data["d"][s], data["n"][s]
        called = n > 0
        cls[i, called] = np.where(d[called] == 0, 0, np.where(d[called] == n[called], 2, 1))
    order = np.argsort(block, kind="stable")
    bounds = np.searchsorted(block[order], np.arange(nblocks + 1))
    num = np.zeros((nblocks, S, S))
    den = np.zeros((nblocks, S, S))
    for b in range(nblocks):
        c = cls[:, order[bounds[b]:bounds[b + 1]]]
        if c.shape[1] == 0:
            continue
        g0, gh, g1 = ((c == k).astype(np.float32) for k in (0, 1, 2))
        hom = g0 + g1
        called = hom + gh
        num[b] = g0 @ g1.T + g1 @ g0.T + 0.5 * (gh @ hom.T + hom @ gh.T)
        den[b] = called @ called.T
    return num, den


def distance(num, den, w=None):
    N = num.sum(0) if w is None else np.tensordot(w, num, 1)
    Dn = den.sum(0) if w is None else np.tensordot(w, den, 1)
    with np.errstate(invalid="ignore", divide="ignore"):
        D = N / Dn
    if np.isnan(D).any():                       # pairs sharing no site: as far apart as any observed pair
        D[np.isnan(D)] = np.nanmax(D) if np.isfinite(D).any() else 1.0
    np.fill_diagonal(D, 0.0)
    return D


# ------------------------------------------------------------------------------------------------- trees
def neighbour_joining(D, names):
    """Unrooted NJ tree as an adjacency dict {node: {neighbour: length}}; leaves are the names."""
    D = np.array(D, float)
    nodes = list(names)
    adj = {n: {} for n in nodes}
    k = 0
    while len(nodes) > 2:
        n = len(nodes)
        r = D.sum(1)
        Q = (n - 2) * D - r[:, None] - r[None, :]
        np.fill_diagonal(Q, np.inf)
        i, j = np.unravel_index(np.argmin(Q), Q.shape)
        li = 0.5 * D[i, j] + (r[i] - r[j]) / (2 * (n - 2))
        lj = D[i, j] - li
        li, lj = max(li, 0.0), max(lj, 0.0)
        u = f"_n{k}"
        k += 1
        adj[u] = {nodes[i]: li, nodes[j]: lj}
        adj[nodes[i]][u] = li
        adj[nodes[j]][u] = lj
        du = 0.5 * (D[i] + D[j] - D[i, j])
        keep = [x for x in range(n) if x not in (i, j)]
        D = np.vstack([np.hstack([D[np.ix_(keep, keep)], du[keep][:, None]]),
                       np.append(du[keep], 0.0)[None, :]])
        nodes = [nodes[x] for x in keep] + [u]
    a, b = nodes
    L = max(D[0, 1], 0.0)
    adj[a][b] = L
    adj[b][a] = L
    return adj


def _side(adj, start, block):
    """Leaves reachable from start without crossing to block."""
    out, stack, seen = set(), [start], {block, start}
    while stack:
        x = stack.pop()
        if len(adj[x]) == 1 and not x.startswith("_n"):
            out.add(x)
        for y in adj[x]:
            if y not in seen:
                seen.add(y)
                stack.append(y)
    if not start.startswith("_n"):
        out.add(start)
    return out


def root_tree(adj, outgroup):
    """Rooted tree {node: [(child, length)]} with root '_root'. The root sits on the edge that separates
    the outgroup leaves from the rest (midpoint of the longest path when there is no outgroup, or on the
    branch of the first outgroup leaf when the outgroup is not monophyletic). Returns (tree, flag)."""
    leaves = {x for x in adj if not x.startswith("_n")}
    og = set(outgroup) & leaves
    edge, flag = None, ""
    if og:
        for u in adj:
            for v in adj[u]:
                if u < v:
                    s = _side(adj, v, u)
                    if s == og or s == leaves - og:
                        edge = (u, v)
                        break
            if edge:
                break
        if edge is None:
            first = sorted(og)[0]
            edge = (first, next(iter(adj[first])))
            flag = "outgroup_not_monophyletic"
    if edge is None:                                  # midpoint rooting
        def far(x):
            dist, stack = {x: 0.0}, [x]
            while stack:
                y = stack.pop()
                for z, ln in adj[y].items():
                    if z not in dist:
                        dist[z] = dist[y] + ln
                        stack.append(z)
            return dist
        d0 = far(next(iter(leaves)))
        a = max((x for x in leaves), key=lambda x: d0[x])
        da = far(a)
        b = max((x for x in leaves), key=lambda x: da[x])
        edge = (a, next(iter(adj[a])))  # refined below
        # walk from b towards a until half the a-b path length is covered
        half = da[b] / 2
        path, x = [b], b
        while x != a:
            x = min(adj[x], key=lambda z: da[z])
            path.append(x)
        acc = 0.0
        for p, q in zip(path, path[1:]):
            acc += adj[p][q]
            if acc >= half:
                edge = (p, q)
                break
        flag = flag or "midpoint_rooted"
    u, v = edge
    L = adj[u][v]
    tree = {"_root": [(u, L / 2), (v, L / 2)]}

    def build(x, parent):
        tree[x] = []
        for y, ln in adj[x].items():
            if y != parent:
                tree[x].append((y, ln))
                build(y, x)
    sys.setrecursionlimit(10000)
    build(u, v)
    build(v, u)
    return tree, flag


def clade_sets(tree, keep):
    """{node: frozenset of leaves in keep below it} for every node of a rooted tree."""
    out = {}

    def walk(x):
        kids = tree.get(x, [])
        if not kids:
            out[x] = frozenset([x]) & keep
            return out[x]
        s = frozenset().union(*(walk(c) for c, _ in kids))
        out[x] = s
        return s
    walk("_root")
    return out


def parents(tree):
    return {c: p for p, kids in tree.items() for c, _ in kids}


def region_clades(tree, sets, region_of, region):
    """Maximal clades whose ingroup leaves all belong to region."""
    par = parents(tree)

    def pure(x):
        s = sets[x]
        return bool(s) and all(region_of[y] == region for y in s)
    out = []
    for x in sets:
        if pure(x) and not (x in par and pure(par[x])):
            out.append(sets[x])
    return out


def to_newick(tree, support):
    def walk(x):
        kids = tree.get(x, [])
        if not kids:
            return x
        inner = ",".join(f"{walk(c)}:{ln:.6g}" for c, ln in kids)
        lab = "" if x == "_root" or support.get(x) is None else f"{round(100 * support[x])}"
        return f"({inner}){lab}"
    return walk("_root") + ";"


# -------------------------------------------------------------------------------------------- jackknife
def jk(fn, *block_arrays):
    """Delete-one-block jackknife of fn(*sums) over the blocks of each (B,) array; returns (est, se)."""
    tot = [a.sum() for a in block_arrays]
    est = fn(*tot)
    used = np.flatnonzero(sum(np.abs(a) for a in block_arrays) > 0)
    if len(used) < 2 or not np.isfinite(est):
        return est, float("nan")
    loo = np.array([fn(*[t - a[b] for t, a in zip(tot, block_arrays)]) for b in used])
    loo = loo[np.isfinite(loo)]
    if len(loo) < 2:
        return est, float("nan")
    return est, float(np.sqrt((len(loo) - 1) / len(loo) * ((loo - loo.mean()) ** 2).sum()))


def ratio(n, d):
    return n / d if d > 0 else float("nan")


# ------------------------------------------------------------------------------------- source per sample
def sample_sources(data, samples, region_of, regions, outgroup_samples, block, nblocks):
    """Outgroup f3(Out; s, region) for every ingroup sample and region, per block."""
    if not outgroup_samples:
        return []
    L = len(block)
    dO = sum(data["d"][s].astype(float) for s in outgroup_samples)
    nO = sum(data["n"][s].astype(float) for s in outgroup_samples)
    pO = np.divide(dO, nO, out=np.zeros(L), where=nO > 0)
    samples = [s for s in samples if s in region_of]          # ingroup only
    dR = {r: sum(data["d"][s].astype(float) for s in samples if region_of[s] == r) for r in regions}
    nR = {r: sum(data["n"][s].astype(float) for s in samples if region_of[s] == r) for r in regions}
    rows = []
    for s in samples:
        ds, ns = data["d"][s].astype(float), data["n"][s].astype(float)
        ps = np.divide(ds, ns, out=np.zeros(L), where=ns > 0)
        own = region_of[s]
        sums = {}
        for r in regions:
            dr, nr = (dR[r] - ds, nR[r] - ns) if r == own else (dR[r], nR[r])
            pr = np.divide(dr, nr, out=np.zeros(L), where=nr > 0)
            ok = (nO > 0) & (ns > 0) & (nr > 0)
            if not ok.any():
                continue
            term = np.where(ok, (pO - ps) * (pO - pr), 0.0)
            sums[r] = (np.bincount(block, weights=term, minlength=nblocks),
                       np.bincount(block, weights=ok.astype(float), minlength=nblocks))
        f3 = {r: jk(ratio, *sums[r]) for r in sums}
        others = sorted((r for r in f3 if r != own and np.isfinite(f3[r][0])), key=lambda r: -f3[r][0])
        row = {"sample": s, "region": own}
        for r in regions:
            row[f"f3_{r}"] = round(f3[r][0], 6) if r in f3 and np.isfinite(f3[r][0]) else ""
        row["closest_other_region"] = others[0] if others else ""
        if len(others) >= 2:
            a, b = others[0], others[1]
            est, se = jk(lambda n1, d1, n2, d2: ratio(n1, d1) - ratio(n2, d2), *sums[a], *sums[b])
            row["next_other_region"] = b
            row["f4_vs_next"] = round(est, 6)
            row["z_vs_next"] = round(est / se, 2) if se and np.isfinite(se) and se > 0 else ""
        else:
            row["next_other_region"] = row["f4_vs_next"] = row["z_vs_next"] = ""
        if others and own in sums:
            a = others[0]
            est, se = jk(lambda n1, d1, n2, d2: ratio(n1, d1) - ratio(n2, d2), *sums[a], *sums[own])
            row["f4_other_vs_own"] = round(est, 6)
            z = est / se if se and np.isfinite(se) and se > 0 else float("nan")
            row["z_other_vs_own"] = round(z, 2) if np.isfinite(z) else ""
            row["closer_to_other_region"] = bool(np.isfinite(z) and z > 3)
        else:
            row["f4_other_vs_own"] = row["z_other_vs_own"] = ""
            row["closer_to_other_region"] = ""
        rows.append(row)
    return rows


# ---------------------------------------------------------------------------------------------- analysis
def tree_analysis(num, den, samples, outgroup_samples, region_of, regions, n_boot, rng):
    ingroup = frozenset(s for s in samples if s not in set(outgroup_samples))
    D = distance(num, den)
    adj = neighbour_joining(D, samples)
    tree, flag = root_tree(adj, outgroup_samples)
    sets = clade_sets(tree, ingroup)
    point = {r: region_clades(tree, sets, region_of, r) for r in regions}
    B = num.shape[0]
    boot_k = {r: [] for r in regions}
    clade_count = Counter()
    for _ in range(n_boot):
        w = rng.multinomial(B, np.full(B, 1.0 / B)).astype(float)
        bt, _f = root_tree(neighbour_joining(distance(num, den, w), samples), outgroup_samples)
        bs = clade_sets(bt, ingroup)
        clade_count.update(set(v for v in bs.values() if 1 < len(v) < len(ingroup)))
        for r in regions:
            boot_k[r].append(len(region_clades(bt, bs, region_of, r)))
    support = {x: (clade_count[s] / n_boot if n_boot else None)
               for x, s in sets.items() if 1 < len(s) < len(ingroup)}
    # best-supported clade that splits each region: holds some but not all of its samples, and others too
    split = {}
    for r in regions:
        rs = frozenset(s for s in ingroup if region_of[s] == r)
        best = (0.0, None)
        for c, cnt in clade_count.items():
            inter = c & rs
            if inter and inter != rs and (c - rs):
                f = cnt / n_boot
                if f > best[0]:
                    best = (f, c)
        split[r] = best
    return {"tree": tree, "flag": flag, "sets": sets, "point": point, "boot_k": boot_k,
            "support": support, "split": split, "clade_count": clade_count}


def region_rows(res, regions, region_of, n_boot, tag):
    rows = []
    for r in regions:
        n = sum(1 for s in region_of if region_of[s] == r)
        k = len(res["point"][r])
        bk = np.array(res["boot_k"][r]) if res["boot_k"][r] else np.array([k])
        f, c = res["split"][r]
        rows.append({"region": r, "snp_set": tag, "n_samples": n, "clades": k,
                     "clades_boot_median": float(np.median(bk)),
                     "p_clades_ge2": round(float(np.mean(bk >= 2)), 3) if n_boot else "",
                     "split_support": round(f, 3) if n_boot else "",
                     "split_clade": " ".join(sorted(c)) if c else "",
                     "evidence": evidence(n, f, n_boot)})
    return rows


def evidence(n, f, n_boot):
    if n < 2:
        return "one sample"
    if not n_boot:
        return "no bootstrap"
    if f >= SPLIT_STRONG:
        return "strong: more than one lineage"
    if f >= SPLIT_MODERATE:
        return "moderate: more than one lineage"
    return "consistent with one lineage"


def define_lineages(res, region_rows_all, region_of, min_samples):
    """{sample: label} with the clades of every region showing more than one lineage as <region>_L<i>."""
    label = dict(region_of)
    lineages = []
    for r in region_rows_all:
        if r["snp_set"] != "all" or not str(r["evidence"]).startswith(("strong", "moderate")):
            continue
        reg = r["region"]
        clades = sorted(res["point"][reg], key=lambda c: (-len(c), sorted(c)))
        for i, c in enumerate(clades, 1):
            name = f"{reg}_L{i}"
            for s in c:
                label[s] = name
            lineages.append({"lineage": name, "region": reg, "n_samples": len(c), "samples": sorted(c),
                             "fit": len(c) >= min_samples})
    return label, lineages


def lineage_sources(lineages, src_rows, label_region, n_by_label, min_samples):
    """Source of each lineage: the label (not of the same region, with >= min_samples samples) that most of
    its samples share most drift with; ties broken by the mean f3."""
    by_sample = {r["sample"]: r for r in src_rows}
    for L in lineages:
        votes, f3sum = Counter(), Counter()
        for s in L["samples"]:
            row = by_sample.get(s) or {}
            cands = {lab: float(row[f"f3_{lab}"]) for lab in n_by_label
                     if label_region[lab] != L["region"] and n_by_label[lab] >= min_samples
                     and row.get(f"f3_{lab}") not in (None, "")}
            if not cands:
                continue
            best = max(cands, key=cands.get)
            votes[best] += 1
            for lab, v in cands.items():
                f3sum[lab] += v
        if votes:
            top = max(votes.values())
            L["source"] = max((lab for lab, v in votes.items() if v == top), key=lambda lab: f3sum[lab])
            L["source_votes"] = f"{votes[L['source']]}/{len(L['samples'])}"
        else:
            L["source"], L["source_votes"] = "", ""
            L["fit"] = False
    return lineages


def draw_tree(res, region_of, outgroup_samples, path, title):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    tree, support = res["tree"], res["support"]
    order, xpos, ypos = [], {}, {}
    og = set(outgroup_samples)
    # the root edge (to the outgroup) is long next to the ingroup's branches: draw it shortened, so the
    # ingroup is readable
    depth_in = {}

    def height(x):
        kids = tree.get(x, [])
        depth_in[x] = max((ln + height(c) for c, ln in kids), default=0.0)
        return depth_in[x]
    height("_root")
    short = {}
    kids0 = tree["_root"]
    longest_in = max(depth_in[c] for c, _ in kids0)
    for c, ln in kids0:
        short[c] = min(ln, 0.15 * longest_in) if og else ln
    shortened = og and any(short[c] < ln for c, ln in kids0)

    def walk(x, depth):
        xpos[x] = depth
        kids = [(c, short.get(c, ln)) for c, ln in tree.get(x, [])]
        if not kids:
            ypos[x] = len(order)
            order.append(x)
            return ypos[x]
        ys = [walk(c, depth + ln) for c, ln in kids]
        ypos[x] = (min(ys) + max(ys)) / 2
        return ypos[x]
    walk("_root", 0.0)
    regions = sorted({region_of[s] for s in region_of if s not in og})
    cmap = plt.get_cmap("tab10" if len(regions) <= 10 else "tab20")
    col = {r: cmap(i) for i, r in enumerate(regions)}
    fig, ax = plt.subplots(figsize=(8, max(4, 0.24 * len(order) + 1)))
    for p, kids in tree.items():
        if not kids:
            continue
        ys = [ypos[c] for c, _ in kids]
        ax.plot([xpos[p], xpos[p]], [min(ys), max(ys)], color="#555", lw=0.8)
        for c, _ in kids:
            ax.plot([xpos[p], xpos[c]], [ypos[c], ypos[c]], color="#555", lw=0.8)
        s = support.get(p)
        if s is not None and s >= 0.5:
            ax.text(xpos[p], ypos[p], f"{round(100 * s)}", fontsize=6, ha="right", va="bottom", color="#333")
    xmax = max(xpos.values()) or 1.0
    for leaf in order:
        c = "#999" if leaf in og else col[region_of[leaf]]
        ax.plot(xpos[leaf], ypos[leaf], "o", ms=4, color=c)
        ax.text(xpos[leaf] + 0.01 * xmax, ypos[leaf], f"{leaf}  [{'outgroup' if leaf in og else region_of[leaf]}]",
                fontsize=6.5, va="center", color=c)
    handles = [plt.Line2D([], [], marker="o", ls="", color=col[r], label=r) for r in regions]
    if og:
        handles.append(plt.Line2D([], [], marker="o", ls="", color="#999", label="outgroup"
                                  + (" (root branch shortened)" if shortened else "")))
    ax.legend(handles=handles, fontsize=7, loc="lower left", frameon=False)
    ax.set_yticks([])
    ax.invert_yaxis()
    ax.set_xlim(-0.02 * xmax, 1.45 * xmax)
    for s_ in ("top", "right", "left"):
        ax.spines[s_].set_visible(False)
    ax.set_xlabel("allele-sharing distance" + (" (root branch not to scale)" if shortened else ""))
    ax.set_title(title, fontsize=9)
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--popmap", required=True)
    ap.add_argument("--outgroup", default=None, help="popmap population holding the outgroup samples")
    ap.add_argument("--ploidy", default="auto")
    ap.add_argument("--block-bp", type=int, default=1_000_000)
    ap.add_argument("--bootstrap", type=int, default=100)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--years", default=None, help="sample,year table: oldest collection year per lineage")
    ap.add_argument("--lineage-min-samples", type=int, default=3,
                    help="smallest lineage given a GADMA fit to date it")
    ap.add_argument("--out", required=True)
    ap.add_argument("--version", action="version", version=VERSION)
    a = ap.parse_args()
    ploidy = {"haploid": "1", "diploid": "2"}.get(a.ploidy, a.ploidy)
    popmap = read_popmap(a.popmap)
    samples_all = list(popmap)
    data = load_counts(a.vcf, {s: s for s in samples_all}, samples_all, "none", None, ploidy)
    samples = [s for s in samples_all if data["n"][s].sum() > 0]
    outgroup_samples = [s for s in samples if a.outgroup and popmap[s] == a.outgroup]
    region_of = {s: popmap[s] for s in samples if s not in set(outgroup_samples)}
    regions = sorted(set(region_of.values()))
    if len(region_of) < 3:
        sys.exit("introductions: fewer than 3 ingroup samples")
    rng = np.random.default_rng(a.seed)
    block, nblocks = make_blocks(data, a.block_bp)
    summary = {"version": VERSION, "n_snps": int(len(block)), "n_blocks": int(nblocks),
               "n_bootstrap": a.bootstrap, "samples": len(region_of), "outgroup_samples": outgroup_samples,
               "rule": (f"split support = bootstrap support of the best-supported clade joining some, not all, of a "
                        f"region's samples with other samples; >= {SPLIT_STRONG:.2f} strong, >= {SPLIT_MODERATE:.2f} "
                        f"moderate evidence for more than one lineage (introduction)")}
    if nblocks < 20:
        summary["warning"] = f"only {nblocks} genomic blocks for the bootstrap: support values are coarse"
    rows = []
    num, den = block_distance_sums(data, samples, block, nblocks)
    res = tree_analysis(num, den, samples, outgroup_samples, region_of, regions, a.bootstrap, rng)
    summary["rooting"] = res["flag"] or "outgroup"
    rows += region_rows(res, regions, region_of, a.bootstrap, "all")
    with open(f"{a.out}_tree.nwk", "w") as fh:
        fh.write(to_newick(res["tree"], res["support"]) + "\n")
    draw_tree(res, {**region_of, **{s: "outgroup" for s in outgroup_samples}}, outgroup_samples,
              f"{a.out}_tree.png",
              f"Sample tree (neighbour joining, {len(block):,} SNPs; node labels: % of {a.bootstrap} block bootstraps)")
    clades = []
    for r in regions:
        for c in res["point"][r]:
            node = next((x for x, s in res["sets"].items() if s == c), None)
            clades.append({"region": r, "n": len(c), "support": "" if len(c) < 2 else
                           round(res["clade_count"][c] / a.bootstrap, 3) if a.bootstrap else "",
                           "samples": " ".join(sorted(c)), "node": node})
    tv = transversion_mask(data)
    summary["n_transversions"] = int(tv.sum())
    if tv.sum() >= MIN_TV and tv.sum() < len(tv):
        dtv = subset_sites(data, tv)
        btv, nbtv = make_blocks(dtv, a.block_bp)
        ntv, dentv = block_distance_sums(dtv, samples, btv, nbtv)
        rtv = tree_analysis(ntv, dentv, samples, outgroup_samples, region_of, regions, a.bootstrap, rng)
        rows += region_rows(rtv, regions, region_of, a.bootstrap, "transversions")
    else:
        summary["transversions_note"] = f"{int(tv.sum())} transversion SNPs (< {MIN_TV}): no transversion-only repeat"
    src = sample_sources(data, samples, region_of, regions, outgroup_samples, block, nblocks)
    summary["sources_by_region"] = {
        r: dict(Counter(x["closest_other_region"] for x in src if x["region"] == r and x["closest_other_region"]))
        for r in regions}
    summary["closer_to_other_region"] = [x["sample"] for x in src if x.get("closer_to_other_region") is True]
    summary["regions"] = rows
    # lineages of regions holding more than one: sources and dating
    label_of, lineages = define_lineages(res, rows, region_of, a.lineage_min_samples)
    years = read_years(a.years) if a.years else {}
    if lineages:
        labels = sorted(set(label_of.values()))
        label_region = {lab: next(region_of[s] for s in label_of if label_of[s] == lab) for lab in labels}
        n_by_label = Counter(label_of.values())
        src_l = sample_sources(data, samples, label_of, labels, outgroup_samples, block, nblocks)
        lineage_sources(lineages, src_l, label_region, n_by_label, a.lineage_min_samples)
    for L in lineages:
        ys = [(years.get(s), s) for s in L["samples"] if years.get(s) is not None]
        L["oldest_year"], L["oldest_sample"] = (min(ys) if ys else ("", ""))
        L["latest_year"] = max(y for y, _ in ys) if ys else ""
        L["n_dated"] = len(ys)
        if not L["fit"] and not L.get("why_not"):
            L["why_not"] = (f"fewer than {a.lineage_min_samples} samples" if L["n_samples"] < a.lineage_min_samples
                            else "no source population")
    summary["lineages"] = [{k: (" ".join(v) if k == "samples" else v) for k, v in L.items()} for L in lineages]
    fit = [L for L in lineages if L["fit"]]
    if fit:
        with open(f"{a.out}_lineage_popmap.txt", "w") as fh:
            for s, p in popmap.items():
                fh.write(f"{s}\t{label_of.get(s, p)}\n")
        with open(f"{a.out}_lineage_sets.txt", "w") as fh:
            for L in fit:
                fh.write(f"{L['source']},{L['lineage']}\n")
    for name, rws in (("regions", rows), ("clades", [{k: v for k, v in c.items() if k != "node"} for c in clades]),
                      ("sample_sources", src), ("lineages", summary["lineages"])):
        cols = list(dict.fromkeys(k for r in rws for k in r)) or ["region"]
        with open(f"{a.out}_{name}.tsv", "w") as fh:
            fh.write("\t".join(cols) + "\n")
            for r in rws:
                fh.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
    with open(f"{a.out}_summary.json", "w") as fh:
        json.dump(summary, fh, indent=1, default=str)
    for r in rows:
        print(f"{r['snp_set']:14s} {r['region']:16s} n={r['n_samples']:3d} clades={r['clades']} "
              f"P(k>=2)={r['p_clades_ge2']} split_support={r['split_support']} -> {r['evidence']}")


if __name__ == "__main__":
    main()
