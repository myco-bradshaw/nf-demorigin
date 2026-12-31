#!/usr/bin/env python3
"""
diyabc_prepare.py - write the histories to compare and the SNP files for DIYABC Random Forest

DIYABC-RF (Collin et al. 2021) simulates many data sets under each candidate history and asks which history's
simulations resemble the real data. It answers "in which order were these regions colonised?" directly, without fitting
a tree or migration rates, but it cannot model gene flow that goes on for long.

Histories come from one of:
  --source S --regions A,B[,C]   one history per order in which the regions can be colonised from S, each region founded
                                 by few individuals from the one before. --second-arrival X adds, for every first region,
                                 a history in which X was colonised twice.
  --scenarios FILE               your own (the scenarios.txt this script writes is a valid example)

The histories are grouped by what they claim (by default: which region was colonised first), and every group gets the same
number of simulations, so no claim starts with an advantage.

Runs: main, plus one per check that applies: without old specimens, without damage-type SNPs (transitions), without the
specimens the haplotype checks flag as mixed, without the samples in --drop.

    diyabc_prepare.py --vcf filtered.vcf.gz --popmap popmap.txt --source Mainland --regions North,South,Islands --out .
writes OUT/scenarios.txt, OUT/plan.json and OUT/runs/<run>/{obs.snp,headerRF.txt,run.json}.
"""
import argparse
import itertools as it
import json
import os
import random
import re
import sys

from demorigin_io import open_any, read_popmap, read_years
from demorigin_version import VERSION

TRANSITIONS = {"AG", "GA", "CT", "TC"}
MIN_COPIES = 4          # genome copies a population needs at a SNP
MIN_SNPS = 1000


# ------------------------------------------------------------------ histories
def history(order, source, number, second=None, again=None):
    """One history, written backwards in time: the last region came from the one before it, ..., the first from the source.
    second: a region that received a second arrival, from the region again."""
    k = len(order)
    size = {p: number[p] for p in order}                                # which N / NF parameter a region uses
    lin = {p: (len(number) + 1 if p == second else number[p]) for p in order}   # which lineage carries it back in time
    lines = [" ".join(f"N{i}" for i in range(1, len(number) + 1)) + (f" N{number[second]}" if second else "")]
    lines += [f"0 sample {i}" for i in range(1, len(number) + 1)]
    if second:
        lines.append(f"ta split {number[second]} {number[again]} {len(number) + 1} ra")
    for j in range(k - 1, -1, -1):
        p, frm = order[j], order[j - 1] if j else source
        lines += [f"t{j}-db varNe {lin[p]} NF{size[p]}", f"t{j} merge {lin.get(frm, 1)} {lin[p]}"]
    name = " > ".join((source, *order)) + (f", then {again} > {second} again" if second else "")
    return {"group": f"{order[0]} first", "name": name, "lines": lines}


def histories(source, regions, second=None):
    """Every order of colonisation, plus (with second) one history per first region with a second arrival there."""
    number = {p: i + 1 for i, p in enumerate((source, *regions))}
    out = []
    for first in regions:
        rest = [r for r in regions if r != first]
        out += [history((first, *o), source, number) for o in it.permutations(rest)]
        if second == first:                      # colonised first, then again from the last region
            order = (first, *reversed(rest))
            out.append(history(order, source, number, second, order[-1]))
        elif second:                             # colonised last, then again from the first region
            order = (first, *[r for r in rest if r != second], second)
            out.append(history(order, source, number, second, first))
    # Times and sizes only matter relative to each other (SNP data carry no clock here): t / 2N is what is compared. The
    # first founding lies 0.03-0.5 x 2N1 ago; later ones any time after it, recent ones as likely as old ones (LU).
    k = len(regions)
    priors = [("N1", "N LU[50000,200000,0,0]")] + [(f"N{i}", "N LU[10000,300000,0,0]") for i in range(2, k + 2)] + \
             [(f"NF{i}", "N LU[100,20000,0,0]") for i in range(2, k + 2)] + [("t0", "T UN[10000,50000,0,0]")] + \
             [(f"t{j}", f"T LU[{500 if j == 1 else 100},50000,0,0]") for j in range(1, k)]
    conditions = [f"t{j}<t{j - 1}" for j in range(k - 1, 0, -1)]
    if second:
        priors.append(("ta", "T UN[20,3000,0,0]"))
        conditions.append(f"ta<t{k - 1}")
    priors.append(("db", "T UN[10,90,0,0]"))
    if second:
        priors.append(("ra", "A UN[0.1,0.9,0,0]"))
    return {"populations": [source, *regions], "scenarios": out, "priors": priors, "conditions": conditions}


def scenarios_text(p):
    t = ["# Histories compared with DIYABC Random Forest. Edit a copy and give it with --diyabc_scenarios.",
         "# populations: 'sample 1' is the first name, 'sample 2' the second, ...", "[populations]", " ".join(p["populations"]), "",
         "# [scenario GROUP | NAME], then DIYABC's scenario lines, going back in time. Groups are what the votes are counted for."]
    for s in p["scenarios"]:
        t += [f"[scenario {s['group']} | {s['name']}]", *s["lines"], ""]
    t += ["# parameter, type (N size, T time, A share), prior: UN uniform or LU log-uniform [low,high,0,0]", "[priors]",
          *[f"{a} {b}" for a, b in p["priors"]], ""]
    if p["conditions"]:
        t += ["[conditions]", *p["conditions"], ""]
    return "\n".join(t)


def read_scenarios(path):
    p = {"populations": [], "scenarios": [], "priors": [], "conditions": []}
    part = None
    with open(path) as fh:
        for n, raw in enumerate(fh, 1):
            line = raw.split("#", 1)[0].strip()
            if not line:
                continue
            if line.startswith("["):
                m = re.fullmatch(r"\[\s*(populations|priors|conditions|scenario)\b\s*(.*?)\s*\]", line)
                if not m:
                    sys.exit(f"{path} line {n}: expected [populations], [scenario GROUP | NAME], [priors] or [conditions], got {line}")
                part = m[1]
                if part == "scenario":
                    g, _, name = (x.strip() for x in m[2].partition("|"))
                    if not g:
                        sys.exit(f"{path} line {n}: a scenario needs a name, e.g. [scenario North first | Mainland > North > South]")
                    p["scenarios"].append({"group": g, "name": name or g, "lines": []})
            elif part == "populations":
                p["populations"] += re.split(r"[\s,]+", line)
            elif part == "scenario":
                p["scenarios"][-1]["lines"].append(line)
            elif part == "priors":
                a, _, b = line.partition(" ")
                if not re.fullmatch(r"[NTA] (UN|LU|NO|LN)\[[^\]]+\]", b.strip()):
                    sys.exit(f"{path} line {n}: a prior looks like 't1 T UN[500,15000,0,0]', got {line}")
                p["priors"].append((a, b.strip()))
            elif part == "conditions":
                p["conditions"].append(line.replace(" ", ""))
            else:
                sys.exit(f"{path} line {n}: text before the first [section]")
    if len(p["populations"]) < 2 or len(p["scenarios"]) < 2 or not p["priors"]:
        sys.exit(f"{path}: needs [populations] with at least two names, at least two [scenario ...] blocks, and [priors]")
    known = {a for a, _ in p["priors"]}
    for s in p["scenarios"]:
        used = {w for l in s["lines"] for w in re.findall(r"[A-Za-z_]\w*", l)} - {"sample", "merge", "split", "varNe", "sexual"}
        if used - known:
            sys.exit(f"{path}: scenario '{s['name']}' uses {', '.join(sorted(used - known))}, which [priors] does not define")
        got = [int(m[1]) for l in s["lines"] for m in [re.fullmatch(r"\S+ sample (\d+).*", l)] if m]
        if sorted(set(got)) != list(range(1, len(p["populations"]) + 1)):
            sys.exit(f"{path}: scenario '{s['name']}' must sample each of the {len(p['populations'])} populations ('0 sample 1', ...)")
    return p


def statistics(n):
    """DIYABC's summary statistics for n populations: [(statistic, 'populations it is computed for')]."""
    join = lambda x: ".".join(map(str, x))     # noqa: E731
    pops = range(1, n + 1)
    one, two = [str(i) for i in pops], [join(c) for c in it.combinations(pops, 2)]
    three = list(it.combinations(pops, 3))
    turn = [join(t) for a, b, c in three for t in ((a, b, c), (b, a, c), (c, a, b))]
    four = list(it.combinations(pops, 4))
    pair = [join(t) for a, b, c, d in four for t in ((a, b, c, d), (a, c, b, d), (a, d, b, c))]
    s = [("ML1p", one), ("ML2p", two), ("ML3p", [join(t) for t in three]), ("HWm", one), ("HWv", one), ("HBm", two), ("HBv", two),
         ("FST1m", one), ("FST1v", one), ("FST2m", two), ("FST2v", two), ("NEIm", two), ("NEIv", two), ("AMLm", turn), ("AMLv", turn),
         ("FST3m", [join(t) for t in three]), ("FST3v", [join(t) for t in three]), ("FST4m", [join(t) for t in four]),
         ("FST4v", [join(t) for t in four]), ("F3m", turn), ("F3v", turn), ("F4m", pair), ("F4v", pair)]
    return [(a, z) for a, z in s if z]


# ------------------------------------------------------------------ data
class Run:
    """One SNP file: which specimens it holds, and the SNPs kept so far."""

    def __init__(self, name, why, region, transversions):
        self.name, self.why, self.region, self.tv = name, why, region, transversions
        self.keep, self.at = [], None

    def offer(self, contig, pos, transition, genos, columns, pops, spacing, maf):
        if self.tv and transition:
            return
        if self.at and self.at[0] == contig and pos - self.at[1] < spacing:
            return
        alt, per = 0, dict.fromkeys(pops, 0)
        for i, s, p in columns:
            for a in genos[i]:
                if a != ".":
                    per[p] += 1
                    alt += a == "1"
        copies = sum(per.values())
        if not copies or min(per.values()) < MIN_COPIES or min(alt, copies - alt) < maf * copies:
            return
        self.keep.append([genos[i] for i, _, _ in columns])
        self.at = (contig, pos)


def write_run(run, out, plan, columns, max_snps, maf, seed):
    keep = run.keep
    if len(keep) > max_snps:
        keep = [keep[i] for i in sorted(random.Random(seed).sample(range(len(keep)), max_snps))]
    d = os.path.join(out, "runs", run.name)
    os.makedirs(d, exist_ok=True)
    width = [max((len(g[k]) for g in keep if g[k] != (".",)), default=1) for k in range(len(columns))]
    diploid = min(width) == 2                      # with haploid samples every genome copy is a row of its own
    with open(os.path.join(d, "obs.snp"), "w") as o:
        o.write(f"<NM=1.0NF> <MAF={maf:g}>\nIND SEX POP " + " ".join(["A" if diploid else "H"] * len(keep)) + "\n")
        for k, (_, s, p) in enumerate(columns):
            if diploid:
                o.write(f"{s} F {p} " + " ".join("9" if "." in g[k] else str(g[k].count("1")) for g in keep) + "\n")
            else:
                for h in range(width[k]):
                    o.write(f"{s}_{h + 1} F {p} " + " ".join(g[k][h].replace(".", "9") if h < len(g[k]) else "9" for g in keep) + "\n")
    sc, pri, con = plan["scenarios"], plan["priors"], plan["conditions"]
    stats = statistics(len(plan["populations"]))
    names = [f"{a}_1_{b}" for a, z in stats for b in z]
    h = [f"obs.snp\n{len(pri)} parameters and {len(names)} summary statistics\n",
         f"{len(sc)} scenarios: " + " ".join(str(len(s["lines"])) for s in sc) + " "]
    for i, s in enumerate(sc, 1):
        h += [f"scenario {i} [{s['weight']:.6f}] ({len(s['lines'])})", *s["lines"]]
    h += ["", f"historical parameters priors ({len(pri)},{len(con)})", *[f"{a} {b}" for a, b in pri], *con]
    h += (["DRAW UNTIL"] if con else []) + ["", "loci description (1)", f"{len(keep)} <{'A' if diploid else 'H'}> G1 from 1", "",
                                            f"group summary statistics ({len(names)})", f"group G1 ({len(names)})",
                                            *[f"{a} {' '.join(z)}" for a, z in stats], "",
                                            "scenario " + " ".join([a for a, _ in pri] + names)]
    with open(os.path.join(d, "headerRF.txt"), "w") as fh:
        fh.write("\n".join(h) + "\n")
    count = {p: sum(q == p for _, _, q in columns) for p in plan["populations"]}
    with open(os.path.join(d, "run.json"), "w") as fh:
        json.dump({"id": run.name, "why": run.why, "snps": len(keep), "snps_available": len(run.keep), "specimens": count,
                   "samples": {s: p for _, s, p in columns}}, fh, indent=1)
    print(f"{run.name:24s}{len(keep):7d} SNPs   " + "  ".join(f"{p} {n}" for p, n in count.items()), flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--vcf", required=True, help="filtered VCF with every SNP (not LD-thinned)")
    ap.add_argument("--popmap", required=True)
    ap.add_argument("--ploidy", default="auto", help="haploid (or 1): one genome copy per specimen, also when called as diploid")
    ap.add_argument("--region-popmap", default=None, help="popmap used instead when --popmap (refined populations) lacks a named one")
    ap.add_argument("--source", default=None, help="population the regions were colonised from")
    ap.add_argument("--regions", default=None, help="the two or three colonised populations, comma-separated")
    ap.add_argument("--second-arrival", default=None, help="a region that may have been colonised twice")
    ap.add_argument("--scenarios", default=None, help="your own histories (instead of --source and --regions)")
    ap.add_argument("--sample-years", default=None)
    ap.add_argument("--old-sample-year", type=int, default=1950, help="specimens collected before this are left out of the no_old_specimens run")
    ap.add_argument("--haplotype-checks", default=None, help="haplotype_checks.py's JSON: its mixed specimens are left out of one run")
    ap.add_argument("--drop", default=None, help="comma-separated samples left out of one extra run")
    ap.add_argument("--transversions-only", action="store_true", help="the VCF holds no transitions: no separate run without them")
    ap.add_argument("--main-only", action="store_true", help="only the main run")
    ap.add_argument("--max-snps", type=int, default=10000)
    ap.add_argument("--min-distance", type=int, default=4000, help="bp between SNPs (the method assumes unlinked SNPs)")
    ap.add_argument("--min-maf", type=float, default=0.05, help="rare variants hold most calling and damage errors")
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--out", default=".")
    ap.add_argument("--version", action="version", version=VERSION)
    a = ap.parse_args()
    haploid = a.ploidy in ("haploid", "1")

    if a.scenarios:
        plan = read_scenarios(a.scenarios)
    else:
        regions = [r.strip() for r in (a.regions or "").split(",") if r.strip()]
        if not a.source or len(regions) not in (2, 3) or a.source in regions or len(set(regions)) != len(regions):
            sys.exit("Give --source and two or three other populations as --regions (for more, write --scenarios).")
        if a.second_arrival and a.second_arrival not in regions:
            sys.exit(f"--second-arrival {a.second_arrival} is not one of the regions ({', '.join(regions)})")
        plan = histories(a.source, regions, a.second_arrival)
    groups = list(dict.fromkeys(s["group"] for s in plan["scenarios"]))
    for s in plan["scenarios"]:
        s["weight"] = 1 / len(groups) / sum(x["group"] == s["group"] for x in plan["scenarios"])
    plan["groups"] = groups
    pops = plan["populations"]

    popmap, years = read_popmap(a.popmap), read_years(a.sample_years)
    missing = [p for p in pops if p not in popmap.values()]
    plan["note"] = ""
    if missing and a.region_popmap:
        regions = read_popmap(a.region_popmap)
        if all(p in regions.values() for p in pops):
            plan["note"] = f"DIYABC used the original regions: the refined populations do not include {', '.join(missing)}."
            print("note: " + plan["note"], file=sys.stderr)
            popmap, missing = regions, []
    if missing:
        sys.exit(f"No sample of {', '.join(missing)} is left after the quality control (populations left: {', '.join(sorted(set(popmap.values())))})")
    region = {s: p for s, p in popmap.items() if p in pops}
    out_of = [("main", "every specimen, every SNP type", set(), False)]
    if not a.main_only:
        old = {s for s in region if years.get(s) and years[s] < a.old_sample_year}
        mixed = set()
        if a.haplotype_checks:
            with open(a.haplotype_checks) as fh:
                mixed = {s for s, f in json.load(fh)["flagged"].items() if f == "mixed"} & set(region)
        drop = {s.strip() for s in (a.drop or "").split(",") if s.strip()}
        if drop - set(region):
            print(f"note: --drop names samples that are not in these populations (ignored): {', '.join(sorted(drop - set(region)))}", file=sys.stderr)
        drop &= set(region)
        if old:
            out_of.append(("no_old_specimens", f"without the {len(old)} specimens collected before {a.old_sample_year}", old, False))
        if not a.transversions_only:
            out_of.append(("no_damage_type_snps", "without C/T and G/A SNPs, the kind DNA damage creates", set(), True))
        if mixed:
            out_of.append(("no_mixed_specimens", f"without {', '.join(sorted(mixed))} (flagged as mixed)", mixed, False))
        if drop:
            out_of.append(("without_chosen_samples", f"without {', '.join(sorted(drop))}", drop, False))

    runs, columns = [], {}
    with open_any(a.vcf) as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            c = line.rstrip("\n").split("\t")
            if line[0] == "#":
                for name, why, gone, tv in out_of:
                    cols = [(i, s, region[s]) for p in pops for i, s in enumerate(c) if i > 8 and region.get(s) == p and s not in gone]
                    few = [p for p in pops if sum(q == p for _, _, q in cols) < 2]
                    if few and name == "main":
                        sys.exit(f"Fewer than 2 specimens of {', '.join(few)} in the VCF: DIYABC needs at least 2 per population.")
                    if few:
                        print(f"note: run {name} skipped: fewer than 2 specimens of {', '.join(few)} would remain", file=sys.stderr)
                        continue
                    runs.append(Run(name, why, region, tv))
                    columns[name] = cols
                everyone = sorted({i for i, _, _ in columns["main"]})
                continue
            if len(c[3]) != 1 or len(c[4]) != 1:
                continue
            pos = int(c[1])
            if all(r.at and r.at[0] == c[0] and pos - r.at[1] < a.min_distance for r in runs):
                continue
            genos = {i: tuple(c[i].split(":", 1)[0].replace("|", "/").split("/")) for i in everyone}
            if haploid:                                     # one genome copy, also when called as diploid; a heterozygote is an error
                genos = {i: g[:1] if len(set(g)) == 1 else (".",) for i, g in genos.items()}
            genos = {i: (".",) if "." in g else g for i, g in genos.items()}
            if any(x not in "01." for g in genos.values() for x in g):
                continue
            for r in runs:
                r.offer(c[0], pos, c[3] + c[4] in TRANSITIONS, genos, columns[r.name], pops, a.min_distance, a.min_maf)
    if len(runs[0].keep) < MIN_SNPS:
        sys.exit(f"Only {len(runs[0].keep)} usable SNPs (at least {MIN_SNPS} are needed): each must be called in every population, "
                 f"have a minor allele at {a.min_maf:g} or more, and lie {a.min_distance} bp from the next.")
    short = [r.name for r in runs if len(r.keep) < MIN_SNPS]
    if short:
        print(f"note: runs skipped with fewer than {MIN_SNPS} SNPs: {', '.join(short)}", file=sys.stderr)
    runs = [r for r in runs if r.name not in short]
    for r in runs:
        write_run(r, a.out, plan, columns[r.name], a.max_snps, a.min_maf, a.seed)
    plan["runs"] = [r.name for r in runs]
    plan["custom"] = bool(a.scenarios)
    plan["min_distance"], plan["min_maf"] = a.min_distance, a.min_maf
    with open(os.path.join(a.out, "plan.json"), "w") as fh:
        json.dump(plan, fh, indent=1)
    with open(os.path.join(a.out, "scenarios.txt"), "w") as fh:
        fh.write(scenarios_text(plan))


if __name__ == "__main__":
    main()
