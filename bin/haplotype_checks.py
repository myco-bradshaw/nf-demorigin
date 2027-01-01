#!/usr/bin/env python3
"""
haplotype_checks.py - recent crashes and founding events, read from long identical stretches of genome

Allele frequencies say little about what happened in the last few hundred generations when each population has a
handful of specimens. Long stretches of identical genome do: few founders leave descendants that inherit the same
long pieces, and recombination and new mutations cut them up a little more each generation.

  1. within a specimen    stretches where a diploid's two genome copies are identical (no heterozygous site). A crash
                          or inbreeding makes many; the longer they are, the more recent it was.
  2. between specimens    stretches where two specimens never show opposite homozygotes (they share a copy). What two
                          crashed populations share beyond what each shares with the baseline comes from their crashes:
                          as much between them as within them means one crash and then spread, little means separate ones.
                          Local inbreeding makes stretches within specimens that other specimens do not share.
  3. linkage decay        how fast r2 between SNPs fades with distance: slow fading means little effective recombination,
                          and then long stretches can be old.

Ages are RELATIVE (this population's crash against that one's). Generations are given only as an upper limit from the
mutation rate (new mutations break identical stretches whatever the recombination rate), or as an estimate when
--recombination-rate is given: the same stretches mean ten times more generations at a tenth of the recombination.

How long is long depends on the species: 20 kb is a long identical stretch in a genome with a SNP every 50 bp and an everyday
one in a mammal's. The length is therefore read from the data (or set with --length): the shortest of a fixed ladder, from
20 kb up, at which identical stretches fill at most a tenth of the genome in the most diverse population.

Specimens with far more heterozygous sites than the rest of their population are flagged (two individuals mixed, or a
cross), as are strongly inbred ones; both are left out of the population medians.

    haplotype_checks.py --vcf filtered.vcf.gz --popmap popmap.txt [--outgroup OUT] --out haplotype
writes OUT_specimens.tsv, OUT_population_pairs.tsv, OUT_specimen_pairs.tsv, OUT_linkage.tsv, OUT_checks.json (with the
findings in words, which the report prints) and OUT_checks.png.
"""
import argparse
import csv
import itertools as it
import json
import sys

import numpy as np

from demorigin_io import open_any, read_popmap
from demorigin_version import VERSION

LADDER = (20_000, 50_000, 100_000, 200_000, 500_000, 1_000_000, 2_000_000, 5_000_000, 10_000_000)   # "long" is one of these (bp)
BACKGROUND = 10.0                               # % of the most diverse population's genome that long stretches may fill
MIN_SITES = 20                                  # a stretch needs this many genotyped sites
CODE = {"0/0": 1, "0/1": 2, "1/0": 2, "1/1": 3, "0": 1, "1": 3}
SAME, SEPARATE = 0.8, 0.35                      # share of a crash's stretches two populations have in common: one crash, separate
YOUNGER, OLDER = 0.55, 1.8                      # crash-age ratios inside this range count as similar (same-age simulations gave 0.67-1.8)
INK, MUTED, ACCENT = "#1f2933", "#7b8794", "#c2410c"
SERIES = ("#1f2933", "#c2410c", "#0f766e", "#7c3aed", "#b45309", "#2563eb", "#be185d", "#4d7c0f")
MIN_EXCESS = 5.0                                # points of genome in long stretches above the baseline: a crash is seen


class Scale:
    """Every distance the checks use, in proportion to what counts as a long stretch in this data set (bp)."""

    def __init__(self, long=20_000):
        self.long, f = int(long), long / 20_000
        self.lengths = tuple(int(f * x) for x in (10_000, 20_000, 50_000, 100_000))     # shares are measured in stretches over these
        self.lone = f * 5_000                       # a mismatch with no other within this distance is a genotyping error
        self.bins = tuple(int(f * x) for x in (0, 100, 300, 1_000, 3_000, 10_000, 30_000, 100_000, 300_000))
        self.units = np.array(self.lengths) / (1_000 * f)     # the lengths for fit_age, whatever the scale: 10, 20, 50, 100
        self.per_kb = f                             # fit_age's decay x 1 / this = per kb
        self.cols = [f"pct_gt{x / 1000:g}kb" for x in self.lengths]
        self.main, self.very_long = self.cols[1], self.cols[3]


def distance(bp):
    """20 kb, 2.5 Mb"""
    return f"{bp / 1e6:g} Mb" if bp >= 1e6 else f"{bp / 1000:g} kb"


def read_genotypes(path, popmap, haploid=False):
    """(samples, haploid flags, genotype matrix samples x sites: 0 missing, 1 hom ref, 2 het, 3 hom alt; positions; contigs)
    haploid: the organism is, whatever the genotypes look like. A specimen without a single heterozygote is taken as haploid too:
    called as diploid, its two copies are one, and its whole genome would count as one identical stretch."""
    rows, pos, ctg, seen = [], [], [], {}
    with open_any(path) as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            c = line.rstrip("\n").split("\t")
            if line[0] == "#":
                ix = [i for i, s in enumerate(c) if i > 8 and s in popmap]
                names, hap = [c[i] for i in ix], [True] * len(ix)
                if len(names) < 2:
                    sys.exit(f"{path}: fewer than two of the popmap's samples are in the VCF")
                continue
            row = bytearray(len(ix))
            for k, i in enumerate(ix):
                g = c[i].split(":", 1)[0].replace("|", "/")
                v = CODE.get(g, 0)
                row[k] = v
                if v == 2 and not haploid:
                    hap[k] = False
            rows.append(bytes(row))
            pos.append(int(c[1]))
            ctg.append(seen.setdefault(c[0], len(seen)))
    if not rows:
        sys.exit(f"{path}: no variant sites")
    G = np.ascontiguousarray(np.frombuffer(b"".join(rows), np.uint8).reshape(len(pos), len(names)).T)
    return names, hap, G, np.array(pos), np.array(ctg)


class Genome:
    """Contig boundaries of the site list, and the share of the genome in stretches between 'breaking' sites."""

    def __init__(self, pos, ctg):
        cut = np.flatnonzero(np.diff(ctg)) + 1
        self.pos, self.ends = pos, list(zip(np.r_[0, cut], np.r_[cut, len(pos)]))
        self.total = float(sum(pos[e - 1] - pos[s] for s, e in self.ends)) or 1.0

    def share(self, breaks, used, lengths, lone=None):
        """% of the genome in stretches longer than each of lengths without a break, and the longest (bp). lone: breaks with no
        other within this distance are forgiven."""
        cum, out, longest = np.r_[0, np.cumsum(used)], np.zeros(len(lengths)), 0
        for s, e in self.ends:
            x = s + np.flatnonzero(breaks[s:e])
            if lone and len(x):
                gap = np.diff(self.pos[x], prepend=-1e12, append=1e12)
                x = x[(gap[:-1] < lone) | (gap[1:] < lone)]
            w = np.r_[s, x, e - 1]
            d, n = self.pos[w[1:]] - self.pos[w[:-1]], cum[w[1:]] - cum[w[:-1]]
            d = d[n >= MIN_SITES]
            for k, m in enumerate(lengths):
                out[k] += d[d > m].sum()
            longest = max(longest, int(d.max()) if len(d) else 0)
        return 100 * out / self.total, longest

    def in_contigs_over(self, bp):
        """Share of the genome in contigs longer than bp."""
        return sum(d for s, e in self.ends if (d := self.pos[e - 1] - self.pos[s]) > bp) / self.total


def choose_scale(genome, G, diploid, pop):
    """(Scale, note or None): what a long stretch is here. diploid: the diploid ingroup specimens' rows of G."""
    if not diploid:
        return Scale(), None
    het = {i: float((G[i] == 2).sum() / max((G[i] > 0).sum(), 1)) for i in diploid}
    top = max({pop[i] for i in diploid}, key=lambda p: med([het[i] for i in diploid if pop[i] == p]))
    share = np.median([genome.share(G[i] == 2, G[i] > 0, LADDER)[0] for i in diploid if pop[i] == top], axis=0)
    spacing = genome.total / max(len(genome.pos), 1)
    for x, v in zip(LADDER, share):
        # long enough to hold the sites a stretch needs, and rare where nothing special happened
        if x >= 2 * MIN_SITES * spacing and v <= BACKGROUND:
            break
    note = None
    if v > BACKGROUND:
        note = (f"Identical stretches over {distance(x)} fill {v:.0f}% of the genome even in {top}, the most diverse population: selfing, haploid "
                "samples called as diploid, or a crash that every population went through. Only differences between populations show here.")
    elif genome.in_contigs_over(5 * x) < 0.5:
        fits = [y for y in LADDER if y <= x and genome.in_contigs_over(5 * y) >= 0.5]
        note = (f"Identical stretches are read badly here: a long one is {distance(x)} in these data, and less than half of the reference lies in "
                f"contigs over {distance(5 * x)}. Contig ends cut stretches short, so crashes can be missed and their ages are too old.")
        x = fits[-1] if fits else LADDER[0]
    return Scale(x), note


def survival(x):
    """Share of a genome descending from a crash that lies in stretches longer than L, with x = 2 t (r + mu) L."""
    return (1 + x) * np.exp(-x)


def fit_age(excess, scale):
    """(share of the genome descending from the crash, lambda per kb) for the excess over the baseline at scale.lengths."""
    from scipy.optimize import least_squares
    L, e = scale.units, np.asarray(excess, float)
    if e.max() <= 0:
        return None, None
    best = min((least_squares(lambda p: (p[0] * survival(p[1] * L) - e) / max(0.05 * e.max(), 1.0), [a, b],
                              bounds=([0, 1e-4], [100, 1])) for a in (15, 50) for b in (0.005, 0.03, 0.1)),
               key=lambda q: q.cost)
    return float(best.x[0]), float(best.x[1]) / scale.per_kb


def age_window(genome, G, ours, baseline, scale):
    """(Scale, the baseline's shares at its lengths) to read a crash's age from. The stretches of a very recent crash are longer than
    any of scale's lengths, which then all hold the same share and say nothing about age: look at longer ones until the share falls."""
    def shares(rows, s):
        return np.array([genome.share(G[i] == 2, G[i] > 0, s.lengths)[0] for i in rows])
    for x in [scale.long] + [y for y in LADDER if y > scale.long and genome.in_contigs_over(5 * y) >= 0.5]:
        s = scale if x == scale.long else Scale(x)
        level = np.median(shares(baseline, s), axis=0)
        e = np.median(shares(ours, s), axis=0) - level
        if e[-1] <= 0.6 * e[0]:
            break
    return s, level


def linkage(G, idx, pos, ctg, rng, bins, pairs=400_000):
    """Mean genotype r2 by distance bin, and between contigs, over SNPs at 20-80% frequency without missing calls."""
    g = G[idx].T.astype(np.float32) - 1
    f = g.mean(1) / 2
    ok = np.flatnonzero((g.min(1) >= 0) & (f >= .2) & (f <= .8) & (g.std(1) > 0))
    if len(ok) < 200:
        return None
    g, p, c = g[ok], pos[ok].astype(np.int64), ctg[ok].astype(np.int64)
    z = (g - g.mean(1, keepdims=True)) / (g.std(1, keepdims=True) * g.shape[1] ** .5)
    key, out = c * 10 ** 10 + p, []

    def r2(a, b):
        return float(((z[a] * z[b]).sum(1) ** 2).mean()) if len(a) >= 200 else None
    for lo, hi in zip(bins[:-1], bins[1:]):
        a = rng.integers(0, len(p), pairs)
        b = np.minimum(np.searchsorted(key, key[a] + rng.integers(max(lo, 1), hi, len(a))), len(p) - 1)
        d = p[b] - p[a]
        k = (c[a] == c[b]) & (d > lo) & (d <= hi)
        out.append(r2(a[k], b[k]))
    a, b = rng.integers(0, len(p), (2, pairs))
    k = c[a] != c[b]
    return out, r2(a[k], b[k]), len(ok)


def half_distance(r2s, unlinked, bins):
    """Distance (bp) at which the r2 above the unlinked level has halved from the shortest bin; None if it never does."""
    if r2s[0] is None or unlinked is None or r2s[0] <= unlinked:
        return None
    mid, half = [(a + b) / 2 for a, b in zip(bins[:-1], bins[1:])], (r2s[0] - unlinked) / 2
    for i in range(1, len(r2s)):
        if r2s[i] is not None and r2s[i] - unlinked <= half:
            y0, y1 = r2s[i - 1] - unlinked, r2s[i] - unlinked
            w = (y0 - half) / (y0 - y1) if y0 > y1 else 1
            return float(np.exp(np.log(mid[i - 1]) + w * (np.log(mid[i]) - np.log(mid[i - 1]))))
    return None


def med(v):
    return float(np.median(v)) if len(v) else None


def flag_specimens(spec, very_long):
    """'mixed' (many more heterozygous sites than its population and than any population's median) or 'inbred'."""
    pops = {r["population"] for r in spec}
    het = {p: med([r["het_pct"] for r in spec if r["population"] == p]) for p in pops}
    top = max(het.values())
    for r in spec:
        same = [x for x in spec if x["population"] == r["population"] and x is not r]
        r["flag"] = ""
        if len(same) >= 2:
            h, long_ = med([x["het_pct"] for x in same]), med([x[very_long] for x in same])
            if r["het_pct"] >= 1.4 * h and r["het_pct"] >= 1.1 * top:
                r["flag"] = "mixed"
            elif r[very_long] >= 10 and r[very_long] >= 3 * long_ and r["het_pct"] <= 0.85 * h:
                r["flag"] = "inbred"


def founding_groups(names, ratio):
    """Populations joined wherever sharing between them is at least SAME of the sharing within them."""
    groups = [{p} for p in names]
    for a, b in it.combinations(names, 2):
        if ratio.get((a, b), 0) >= SAME:
            ga, gb = (next(g for g in groups if x in g) for x in (a, b))
            if ga is not gb:
                ga |= gb
                groups.remove(gb)
    return [sorted(g, key=names.index) for g in groups]


STAYED_SMALL = ("This dates the last time the population was small: one founded long ago whose numbers stayed low looks as recent as its latest "
                "low.")


def listed(names):
    names = [str(n) for n in names]
    return names[0] if len(names) == 1 else ", ".join(names[:-1]) + " and " + names[-1] if names else ""


def rounded(x):
    """Two significant figures, thousands separated."""
    return f"{float(f'{x:.2g}'):,.0f}"


def findings(res, spec, ratio, ld_rows, scale):
    """[(kind, sentence)] for the report: kind is answer, caveat or note (make_report.py's verdict sections)."""
    out, pops, crashed, ref = [], res["populations"], res["crashed"], res["reference"]
    if not pops:
        return [("note", "Haplotype checks: no diploid specimens (none has a heterozygous site), so there are no identical stretches to read.")]
    base = res["baseline"]
    if not crashed:
        out.append(("answer", f"No recent crash in any population: long identical stretches are about as rare everywhere as in {base}, "
                              "the most diverse population (haplotype checks)."))
    else:
        share = ", ".join(f"{p} {pops[p][scale.main]:.0f}%" for p in crashed)
        out.append(("answer", f"A recent crash (few founders, or numbers that fell or stayed low) shows in {listed(crashed)}: long identical stretches "
                              f"(over {distance(scale.long)}) fill {share} of a specimen's genome, against {pops[base][scale.main]:.0f}% in {base} "
                              "(haplotype checks)."))
        q = {p: pops[p]["age_vs_reference"] for p in crashed if p != ref}
        for word, ps in (("younger than", [p for p in q if q[p] < YOUNGER]), ("older than", [p for p in q if q[p] > OLDER]),
                         ("about as old as", [p for p in q if YOUNGER <= q[p] <= OLDER])):
            if ps:
                out.append(("answer", f"The crash in {listed(ps)} is {word} the one in {ref}: identical stretches there imply "
                                      f"{listed([f'{q[p]:.1f}' for p in ps])} times its age. Ratios from {YOUNGER} to {OLDER} are within the "
                                      "method's error."))
        own = [p for p in crashed if pops[p].get("population_wide") is False]
        if own:
            out.append(("caveat", f"In {listed(own)}, specimens hold more identical stretches than they share with each other: part of the "
                                  "signal is local inbreeding, not a crash of the whole population."))
        few = [p for p in crashed if pops[p]["specimens"] < 3]
        if few:
            out.append(("caveat", f"The crash in {listed(few)} rests on fewer than 3 diploid specimens: treat it as provisional."))
        groups = res["founding_groups"]
        for g in groups:
            if len(g) > 1:
                r = [v for (a, b), v in ratio.items() if a in g and b in g and v is not None]
                span = f"{100 * min(r):.0f}%" if len(r) == 1 else f"{100 * min(r):.0f}-{100 * max(r):.0f}%"
                out.append(("answer", f"{listed(g)} share one crash: specimens of different regions have {span} of the stretches in common that "
                                      "specimens of the same region have. So the founders came once and then spread. Arrivals of different "
                                      "founders would each have left their own stretches; several arrivals from one small source population "
                                      "look the same as one."))
        apart = [k for k, v in ratio.items() if v <= SEPARATE]
        partly = [k for k, v in ratio.items() if SEPARATE < v < SAME]
        if apart:
            out.append(("answer", "Separate crashes, not one shared: " + "; ".join(f"{a} and {b} ({100 * ratio[a, b]:.0f}%)" for a, b in apart)
                                  + ". Each went through its own; one may still have been founded from the other."))
        if partly:
            out.append(("answer", "Partly shared crashes: " + "; ".join(f"{a} and {b} ({100 * ratio[a, b]:.0f}%)" for a, b in partly)
                                  + ". Typical of a chain of foundings, each with a crash of its own, or of later mixing."))
        a_rate, m = res["recombination_rate"], res["mutation_rate"]
        if a_rate:
            gens = ", ".join(f"{rounded(pops[p]['generations'])} ({p})" for p in crashed)
            out.append(("answer", f"Age of the crashes at {a_rate:g} cM/Mb: about {gens} generations (within a factor of 1.7 in simulations). "
                                  + STAYED_SMALL))
        else:
            cap = (". New mutations alone set an upper limit: at " + f"{m:g} per site per generation, about "
                   + ", ".join(f"{rounded(pops[p]['generations_max'])} ({p})" for p in crashed) + " generations. " if m else ". ")
            out.append(("caveat", "The crashes have no age in generations without a recombination rate (--recombination_rate)" + cap
                                  + STAYED_SMALL))
    for r in spec:
        same = med([x["het_pct"] for x in spec if x["population"] == r["population"] and x is not r])
        if r["flag"] == "mixed":
            out.append(("caveat", f"{r['sample']} ({r['population']}) is heterozygous at {r['het_pct']:.0f}% of the SNPs, against {same:.0f}% in the "
                                  "rest of its population: probably two individuals mixed, or a cross between lineages. Check it before trusting "
                                  "results that lean on it."))
        elif r["flag"] == "inbred":
            out.append(("note", f"{r['sample']} ({r['population']}) is strongly inbred ({r[scale.very_long]:.0f}% of its genome in stretches over "
                                f"{distance(scale.lengths[3])}), as captive or cultivated strains often are; it is left out of its population's "
                                "medians."))
    far = [r for r in ld_rows if r["half_distance_bp"]]
    if far:
        out.append(("note", "Linkage between SNPs halves within " + ", ".join(f"{r['half_distance_bp'] / 1000:.1f} kb ({r['population']})" for r in far)
                    + ". The longer it lasts, the less recombination, and the older long stretches can be."))
    return out + [("note", n) for n in res["notes"]]


def draw(path, res, spec, M, order, ld_rows, scale):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False, "axes.labelcolor": INK, "text.color": INK,
                         "axes.edgecolor": MUTED, "xtick.color": INK, "ytick.color": INK})
    names = [p for p in order if any(r["population"] == p for r in spec)]
    share = [p for p in order if (p, p) in M]
    n = 1 + (len(share) > 1) + bool(ld_rows)
    fig, axes = plt.subplots(1, n, figsize=(4.4 * n, max(3.2, 0.5 * len(names) + 1.6)), layout="constrained", squeeze=False)
    axes = list(axes[0])
    ax = axes.pop(0)
    for y, p in enumerate(names):
        rows = sorted((r for r in spec if r["population"] == p), key=lambda r: r[scale.main])
        jit = np.linspace(-.16, .16, len(rows)) if len(rows) > 1 else [0]
        for r, j in zip(rows, jit):
            ax.plot(r[scale.main], y + j, "o", ms=5, mfc="white" if r["flag"] else ACCENT, mec=ACCENT, alpha=.85)
        mid = res["populations"].get(p, {}).get(scale.main)
        if mid is not None:
            ax.plot([mid, mid], [y - .32, y + .32], color=INK, lw=2)
    ax.set_yticks(range(len(names)), names)
    ax.set_ylim(len(names) - .4, -.6)
    ax.margins(x=.06)
    ax.grid(axis="x", color="#e4e7eb", lw=.7)
    ax.set_axisbelow(True)
    ax.set_xlabel(f"% of genome in identical stretches > {distance(scale.long)}\n(dot: specimen, open: flagged; line: median)")
    ax.set_title("Within specimens", loc="left", fontsize=11)
    if len(share) > 1:
        ax = axes.pop(0)
        V = np.array([[M.get((a, b), M.get((b, a), [np.nan] * 2))[1] for b in share] for a in share], float)
        top = max(np.nanmax(V), 1)
        cmap = LinearSegmentedColormap.from_list("share", ["#fdf3ec", ACCENT])
        ax.imshow(V, cmap=cmap, vmin=0, vmax=top)
        for i in range(len(share)):
            for j in range(len(share)):
                if np.isfinite(V[i, j]):
                    ax.text(j, i, f"{V[i, j]:.0f}", ha="center", va="center", color="white" if V[i, j] > .8 * top else INK)
        ax.set_xticks(range(len(share)), share, rotation=35, ha="right", rotation_mode="anchor")
        ax.set_yticks(range(len(share)), share)
        ax.tick_params(length=0)
        ax.spines[:].set_visible(False)
        ax.set_title(f"Between specimens: % of genome shared\nin stretches > {distance(scale.long)} (median of pairs)", loc="left", fontsize=11)
    if ld_rows:
        ax = axes.pop(0)
        x = [(a * b) ** .5 if a else b / 2 for a, b in zip(scale.bins[:-1], scale.bins[1:])]
        for k, r in enumerate(ld_rows):
            y = [r[f"r2_to_{b}bp"] for b in scale.bins[1:]]
            ok = [i for i, v in enumerate(y) if v is not None]
            ax.plot([x[i] for i in ok], [y[i] for i in ok], marker="os^Dv<>p"[k % 8], ms=5, lw=1.6, color=SERIES[k % len(SERIES)], label=r["population"])
        ax.set_xscale("log")
        ticks = [t for t in (100, 1_000, 10_000, 100_000, 1_000_000, 10_000_000, 100_000_000) if scale.bins[1] / 2 <= t <= scale.bins[-1]]
        ax.set_xticks(ticks, [f"{t} bp" if t < 1000 else distance(t) for t in ticks])
        ax.set_ylim(0, None)
        ax.grid(axis="y", color="#e4e7eb", lw=.7)
        ax.set_xlabel("distance between SNPs")
        ax.set_ylabel("linkage (mean r²)")
        ax.set_title("Linkage decay", loc="left", fontsize=11)
        ax.legend(frameon=False, fontsize=9)
    fig.savefig(path, dpi=160)
    plt.close(fig)


def write_tsv(path, rows, cols):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: ("" if v is None else f"{v:.4g}" if isinstance(v, float) else v) for k, v in r.items()})


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--vcf", required=True, help="filtered VCF with every SNP (not LD-thinned)")
    ap.add_argument("--popmap", required=True)
    ap.add_argument("--outgroup", default=None, help="outgroup population: a control that should share nothing")
    ap.add_argument("--ploidy", default="auto", help="haploid (or 1): every specimen has one genome copy, also when called as diploid")
    ap.add_argument("--mutation-rate", type=float, default=None, help="per site per generation: gives the upper limit on ages")
    ap.add_argument("--recombination-rate", type=float, default=None, help="cM per Mb: gives ages in generations")
    ap.add_argument("--length", type=int, default=None, help="bp a long identical stretch has (default: read from the data, 20 kb or more)")
    ap.add_argument("--max-pairs", type=int, default=300, help="specimen pairs compared per pair of populations")
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--out", default="haplotype")
    ap.add_argument("--version", action="version", version=VERSION)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    popmap = read_popmap(a.popmap)
    names, hap, G, pos, ctg = read_genotypes(a.vcf, popmap, a.ploidy in ("haploid", "1"))
    pop = [popmap[s] for s in names]
    order = [p for p in dict.fromkeys(popmap.values()) if p in pop and p != a.outgroup]
    genome, notes = Genome(pos, ctg), []
    scale, note = choose_scale(genome, G, [i for i in range(len(names)) if not hap[i] and pop[i] != a.outgroup and (G[i] > 0).any()], pop)
    if a.length:
        scale, note = Scale(a.length), None
    if note:
        notes.append(note)
    cols, main_ = scale.cols, scale.main

    # 1. within specimens
    spec = []
    for i, s in enumerate(names):
        if hap[i] or pop[i] == a.outgroup:
            continue
        used, het = G[i] > 0, G[i] == 2
        if not used.any():
            continue
        v, longest = genome.share(het, used, scale.lengths)
        spec.append({"row": i, "population": pop[i], "sample": s, "sites": int(used.sum()), "het_pct": 100 * float(het.sum() / used.sum()),
                     **{c: float(x) for c, x in zip(cols, v)}, "longest_kb": longest / 1000})
    if spec:
        flag_specimens(spec, scale.very_long)
    clean = [r for r in spec if not r["flag"]]
    by = {p: [r for r in clean if r["population"] == p] for p in order}
    by = {p: v for p, v in by.items() if v}
    # the baseline: the most diverse population (what identical stretches look like without a crash)
    base = max(by, key=lambda p: med([r["het_pct"] for r in by[p]])) if by else None
    level = np.array([med([r[c] for r in by[base]]) for c in cols]) if base else None
    pops = {}
    for p in by:
        excess = med([r[main_] for r in by[p]]) - level[1]
        crash = p != base and excess >= MIN_EXCESS
        s_fit, low = age_window(genome, G, [r["row"] for r in by[p]], [r["row"] for r in by[base]], scale) if crash else (scale, level)
        for r in by[p]:
            got = genome.share(G[r["row"]] == 2, G[r["row"]] > 0, s_fit.lengths)[0]
            r["founder_share"], r["decay_per_kb"] = fit_age(got - low, s_fit) if p != base else (None, None)
        lam = [r["decay_per_kb"] for r in by[p] if r["decay_per_kb"] and r[main_] - level[1] > MIN_EXCESS / 2]
        pops[p] = {"specimens": len(by[p]), "het_pct": med([r["het_pct"] for r in by[p]]),
                   "het_vs_baseline_pct": 100 * med([r["het_pct"] for r in by[p]]) / med([r["het_pct"] for r in by[base]]),
                   **{c: med([r[c] for r in by[p]]) for c in cols}, "crash": bool(crash and lam),
                   "founder_share": med([r["founder_share"] for r in by[p] if r["founder_share"]]) if crash and lam else None,
                   "decay_per_kb": med(lam) if crash and lam else None}
    crashed = [p for p in pops if pops[p]["crash"]]
    ref = max(crashed, key=lambda p: (pops[p]["specimens"], -list(pops).index(p))) if crashed else None
    for p in crashed:
        d = pops[p]
        lam = d["decay_per_kb"] / 1000
        d["age_vs_reference"] = d["decay_per_kb"] / pops[ref]["decay_per_kb"]
        if a.mutation_rate:
            d["generations_max"] = lam / (2 * a.mutation_rate)
        if a.recombination_rate:
            d["generations"] = lam / (2 * (a.recombination_rate * 1e-8 + (a.mutation_rate or 0)))

    # 2. between specimens
    flagged = {r["sample"]: r["flag"] for r in spec if r["flag"]}
    every = order + ([a.outgroup] if a.outgroup and a.outgroup in pop else [])
    members = {p: [i for i in range(len(names)) if pop[i] == p] for p in every}
    pair_rows, shared = [], {}
    s_main, s_longer = (c.replace("pct_", "shared_") for c in cols[1:3])
    for x, y in it.combinations_with_replacement(every, 2):
        q = list(it.combinations(members[x], 2)) if x == y else list(it.product(members[x], members[y]))
        if len(q) > a.max_pairs:
            q = [q[k] for k in sorted(rng.choice(len(q), a.max_pairs, replace=False))]
        for i, j in q:
            opp = ((G[i] == 1) & (G[j] == 3)) | ((G[i] == 3) & (G[j] == 1))
            v, _ = genome.share(opp, (G[i] > 0) & (G[j] > 0), scale.lengths, scale.lone)
            pair_rows.append({"population_1": x, "sample_1": names[i], "population_2": y, "sample_2": names[j],
                              s_main: float(v[1]), s_longer: float(v[2]),
                              "flagged": ",".join(sorted({flagged[s] for s in (names[i], names[j]) if s in flagged}))})
            if not pair_rows[-1]["flagged"]:
                shared.setdefault((x, y), []).append(v)
    M = {k: np.median(np.array(v), axis=0) for k, v in shared.items()}
    floor = med([M[k][1] for k in M if (a.outgroup in k) and k[0] != k[1]]) or 0.0 if a.outgroup else 0.0
    pp_rows, ratio = [], {}
    for (x, y), m in M.items():
        r = {"population_1": x, "population_2": y, "pairs": len(shared[x, y]), s_main: float(m[1]), s_longer: float(m[2]),
             "lowest": float(min(v[1] for v in shared[x, y])), "highest": float(max(v[1] for v in shared[x, y]))}
        # beyond what both share with the baseline population anyway: only stretches from their own crash(es) count
        if x != y and x in crashed and y in crashed and (x, x) in M and (y, y) in M:
            old = [M.get((base, p), M.get((p, base))) for p in (x, y)]
            back = float(np.mean([o[1] for o in old])) if all(o is not None for o in old) else floor
            within = (M[x, x][1] + M[y, y][1]) / 2 - back
            if within >= MIN_EXCESS:
                r["background"] = back
                r["between_vs_within"] = ratio[x, y] = float(max(0, m[1] - back) / within)
                r["reading"] = ("one shared crash" if ratio[x, y] >= SAME else "separate crashes" if ratio[x, y] <= SEPARATE else "partly shared")
        pp_rows.append(r)
    groups = founding_groups([p for p in crashed if (p, p) in M], {k: v for k, v in ratio.items() if v is not None})
    # a crash other specimens of the population share, against stretches of its own (local inbreeding)
    for p in crashed:
        if (p, p) in M and base and (base, base) in M:
            pops[p]["shared_within"] = float(M[p, p][1])
            pops[p]["population_wide"] = bool(M[p, p][1] - floor >= pops[p][main_])

    # 3. linkage decay
    ld_rows = []
    for p in order:
        idx = [i for i in members[p] if not hap[i] and names[i] not in flagged]
        res = linkage(G, idx, pos, ctg, rng, scale.bins) if len(idx) >= 4 else None
        if res:
            r2s, un, n = res
            ld_rows.append({"population": p, "specimens": len(idx), "snps": n, **{f"r2_to_{b}bp": v for b, v in zip(scale.bins[1:], r2s)},
                            "r2_unlinked": un, "half_distance_bp": half_distance(r2s, un, scale.bins)})

    if any(hap[i] for i in range(len(names)) if pop[i] != a.outgroup):
        notes.append("Haploid samples have one genome copy, so they are compared with other specimens but have no stretches of their own.")
    if a.outgroup and floor > 2:
        notes.append(f"Ingroup and outgroup specimens share {floor:.1f}% of the genome in stretches over {distance(scale.long)}, where none is expected: "
                     "part of the sharing is an artefact (regions with few usable SNPs). It is subtracted before populations are compared.")
    write_tsv(a.out + "_specimens.tsv", sorted(spec, key=lambda r: (order.index(r["population"]), r["sample"])),
              ["population", "sample", "sites", "het_pct", *cols, "longest_kb", "founder_share", "decay_per_kb", "flag"])
    write_tsv(a.out + "_population_pairs.tsv", pp_rows, ["population_1", "population_2", "pairs", s_main, s_longer,
                                                         "lowest", "highest", "background", "between_vs_within", "reading"])
    write_tsv(a.out + "_specimen_pairs.tsv", sorted(pair_rows, key=lambda r: -r[s_main]),
              ["population_1", "sample_1", "population_2", "sample_2", s_main, s_longer, "flagged"])
    write_tsv(a.out + "_linkage.tsv", ld_rows, ["population", "specimens", "snps", *[f"r2_to_{b}bp" for b in scale.bins[1:]],
                                                "r2_unlinked", "half_distance_bp"])
    res = {"sites": len(pos), "long_stretch_bp": scale.long, "length_set_by": "user" if a.length else "data", "length_columns": cols,
           "baseline": base, "populations": pops, "crashed": crashed, "reference": ref,
           "founding_groups": groups, "flagged": flagged, "outgroup_floor": floor, "younger_below": YOUNGER, "older_above": OLDER,
           "mutation_rate": a.mutation_rate, "recombination_rate": a.recombination_rate, "notes": notes}
    res["findings"] = findings(res, spec, ratio, ld_rows, scale)
    with open(a.out + "_checks.json", "w") as fh:
        json.dump(res, fh, indent=1)
    if spec:
        draw(a.out + "_checks.png", res, spec, M, order, ld_rows, scale)
    print(f"{len(pos)} sites, {len(names)} specimens; long stretch: {distance(scale.long)}; baseline {base}; crash seen in {', '.join(crashed) or 'none'}; "
          f"founding groups {groups}; flagged {flagged or 'none'}")


if __name__ == "__main__":
    main()
