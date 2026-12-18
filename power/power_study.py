#!/usr/bin/env python3
"""Power study for demorigin: simulate your hypotheses with your sample design, run the pipeline on
each replicate, and score what it recovers.

  simulate   scenarios.yml -> <outdir>/<scenario>/rep<k>/ {sim.vcf.gz, popmap.txt, coords.csv,
             sample_years.csv, truth.json} and <outdir>/run_all.sh (one `nextflow run` per replicate)
  summarize  reads each replicate's results/ and truth.json -> power_replicates.tsv, power_summary.tsv,
             power_summary.md

Simulation (msprime): each population is founded from its source `years` before sampling with
`founder` individuals and grows exponentially to its present size; the outgroup splits off the root.
Historical specimens are sampled at their collection year (the models assume contemporaneous samples,
so this is part of what is tested). Genotypes get missingness (higher for historical specimens) and,
in historical specimens, residual C->T / G->A errors.

Scored per replicate (truth from the scenario):
  topology   for each fitted trio: is the first-diverging population the true one?
  origin     is the population nearest each origin estimate (psi/TDOA, diversity cline) the root?
  dating     P(after threshold year) for the focal split; correct if >= 0.95 when the truth is after,
             <= 0.05 when before ('uncertain' otherwise)
  founder    estimated founding size of the most bottlenecked population in the scenario
"""
import argparse
import csv
import glob
import gzip
import json
import math
import os
import random
import shlex
import sys

import msprime
import numpy as np
import yaml

HERE = os.path.dirname(os.path.realpath(__file__))
PIPELINE = os.path.dirname(HERE)


# ---------------------------------------------------------------- scenario -> truth
def ancestry_path(pop, events):
    """[(time_years, population)] the lineage of `pop` passes through, going back in time."""
    parent = {e["pop"]: (e["years"], e["from"]) for e in events}
    path, t, p = [(0.0, pop)], 0.0, pop
    while p in parent:
        t, p = parent[p]
        path.append((t, p))
    return path


def pair_split(a, b, events):
    """Years back to the first time the lineages of a and b are in the same population."""
    ta = {pop: t for t, pop in ancestry_path(a, events)}
    tb = {pop: t for t, pop in ancestry_path(b, events)}
    common = [max(ta[p], tb[p]) for p in ta if p in tb]
    return min(common) if common else math.inf


def first_diverging(trio, events):
    """Population of the trio whose split from the other two is oldest (None if no single one)."""
    t = {p: min(pair_split(p, q, events) for q in trio if q != p) for p in trio}
    oldest = max(t.values())
    who = [p for p in trio if t[p] == oldest]
    return who[0] if len(who) == 1 else None


def root_of(events, pops):
    founded = {e["pop"] for e in events}
    roots = [p for p in pops if p not in founded]
    return roots[0] if len(roots) == 1 else None


# ---------------------------------------------------------------- simulate
def demography(sc, g):
    d = msprime.Demography()
    for p, n in sc["sizes"].items():
        d.add_population(name=p, initial_size=float(n))
    for e in sorted(sc["events"], key=lambda e: e["years"]):
        tg = e["years"] / g
        if e.get("founder"):   # exponential growth from the founder size at founding to the present size
            n_now = float(sc["sizes"][e["pop"]])
            rate = math.log(n_now / float(e["founder"])) / tg
            d.add_population_parameters_change(time=0, population=e["pop"], growth_rate=rate)
        d.add_mass_migration(time=tg, source=e["pop"], dest=e["from"], proportion=1.0)
        d.add_population_parameters_change(time=tg, population=e["pop"], growth_rate=0)
    d.sort_events()
    return d


def simulate(cfg, name, sc, rep, outdir, seed):
    g, mu = float(cfg["generation_time"]), float(cfg["mutation_rate"])
    rng = random.Random(seed)
    year0 = int(cfg["sampling_year"])
    samples, sample_sets = [], []
    for pop, des in cfg["design"].items():
        if des.get("n"):
            sample_sets.append(msprime.SampleSet(des["n"], population=pop, time=0, ploidy=2))
            samples += [(f"{pop}_{i}", pop, None) for i in range(des["n"])]
        for k, y in enumerate(des.get("historical", []) or []):
            sample_sets.append(msprime.SampleSet(1, population=pop, time=max(0.0, (year0 - y) / g), ploidy=2))
            samples.append((f"{pop}_h{k}_{y}", pop, y))
    dem = demography(sc, g)
    gen = cfg["genome"]
    os.makedirs(outdir, exist_ok=True)
    bases = "ACGT"
    miss = cfg.get("missing", {})
    dmg = float(cfg.get("damage_error", 0))
    with gzip.open(os.path.join(outdir, "sim.vcf.gz"), "wt") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        for c in range(gen["chromosomes"]):
            fh.write(f"##contig=<ID=chr{c + 1},length={gen['length']}>\n")
        fh.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(s[0] for s in samples) + "\n")
        n_snps = 0
        for c in range(gen["chromosomes"]):
            ts = msprime.sim_ancestry(samples=sample_sets, demography=dem, sequence_length=gen["length"],
                                      recombination_rate=float(gen["recombination_rate"]), random_seed=seed + c)
            ts = msprime.sim_mutations(ts, rate=mu, random_seed=seed + 1000 + c, discrete_genome=True,
                                       model=msprime.BinaryMutationModel())
            last = 0
            for v in ts.variants():
                if len(v.site.mutations) != 1:
                    continue
                pos = int(v.site.position) + 1
                if pos <= last:
                    continue
                last = pos
                ref = rng.choice(bases)
                alt = rng.choice([b for b in bases if b != ref])
                damage_site = (ref, alt) in (("C", "T"), ("G", "A"))
                gts = v.genotypes.reshape(-1, 2)
                cols = []
                for (sid, pop, y), (a1, a2) in zip(samples, gts):
                    hist = y is not None
                    if rng.random() < (miss.get("historical", 0) if hist else miss.get("modern", 0)):
                        cols.append("./.")
                        continue
                    if hist and damage_site and dmg:
                        a1 = 1 if (a1 == 0 and rng.random() < dmg) else a1
                        a2 = 1 if (a2 == 0 and rng.random() < dmg) else a2
                    cols.append(f"{a1}/{a2}")
                fh.write(f"chr{c + 1}\t{pos}\t.\t{ref}\t{alt}\t50\tPASS\t.\tGT\t" + "\t".join(cols) + "\n")
                n_snps += 1
    with open(os.path.join(outdir, "popmap.txt"), "w") as fh:
        fh.writelines(f"{s}\t{p}\n" for s, p, _ in samples)
    with open(os.path.join(outdir, "sample_years.csv"), "w") as fh:
        fh.write("sample,year\n" + "".join(f"{s},{y if y else year0}\n" for s, _, y in samples))
    with open(os.path.join(outdir, "coords.csv"), "w") as fh:
        fh.write("population,latitude,longitude\n")
        fh.writelines(f"{p},{la},{lo}\n" for p, (la, lo) in cfg["coords"].items() if p != cfg.get("outgroup"))
    pops = [p for p in sc["sizes"]]
    ingroup = [p for p in pops if p != cfg.get("outgroup")]
    ing_events = [e for e in sc["events"] if e["pop"] != cfg.get("outgroup")]
    a, b = sc["focal_pair"]
    t_focal = pair_split(a, b, sc["events"])
    founders = [e for e in sc["events"] if e.get("founder") and e["pop"] != cfg.get("outgroup")]
    bott = min(founders, key=lambda e: e["founder"] / float(sc["sizes"][e["pop"]])) if founders else None
    truth = {"scenario": name, "replicate": rep, "description": sc.get("description", ""),
             "root": root_of(ing_events, ingroup), "events": sc["events"], "ingroup": ingroup,
             "focal_pair": [a, b], "focal_split_years": t_focal,
             "focal_after_threshold": ((year0 - t_focal) >= int(cfg["threshold_year"])
                                      if cfg.get("threshold_year") is not None else None),
             "bottleneck_pop": bott["pop"] if bott else None,
             "bottleneck_founder_fraction": (bott["founder"] / float(sc["sizes"][bott["pop"]])) if bott else None,
             "n_snps": n_snps, "callable_length": gen["chromosomes"] * gen["length"],
             "seed": seed}
    with open(os.path.join(outdir, "truth.json"), "w") as fh:
        json.dump(truth, fh, indent=1)
    return truth


def cmd_simulate(a):
    cfg = yaml.safe_load(open(a.scenarios))
    an = cfg.get("analysis", {})
    lines = ["#!/usr/bin/env bash", "# one demorigin run per replicate; run in order, or submit each line as a job",
             "set -uo pipefail"]
    for si, (name, sc) in enumerate(cfg["scenarios"].items()):
        for k in range(a.replicates):
            d = os.path.abspath(os.path.join(a.outdir, name, f"rep{k + 1}"))
            t = simulate(cfg, name, sc, k + 1, d, a.seed + 1000 * si + 17 * k)
            print(f"{name} rep{k + 1}: {t['n_snps']} SNPs, focal split {t['focal_split_years']:.0f} y", file=sys.stderr)
            args = ["nextflow", "run", a.pipeline, "-profile", a.profile, "-work-dir", os.path.join(d, "work"),
                    "--vcf", os.path.join(d, "sim.vcf.gz"), "--popmap", os.path.join(d, "popmap.txt"),
                    "--pop_coords", os.path.join(d, "coords.csv"), "--sample_years", os.path.join(d, "sample_years.csv"),
                    "--ancestral", "outgroup", "--outgroup_pop", cfg.get("outgroup", "OUT"),
                    "--pop_sets", "auto", "--callable_length", str(t["callable_length"]),
                    "--sampling_year", str(cfg["sampling_year"]),
                    *(["--dating_threshold_year", str(cfg["threshold_year"])]
                      if cfg.get("threshold_year") is not None else []),
                    "--skip_structure", "--outdir", os.path.join(d, "results"), "-ansi-log", "false"]
            for key in ("mutation_rate", "mutation_rate_range", "generation_time", "generation_time_range"):
                if an.get(key) is not None:
                    args += [f"--{key}", str(an[key])]
            args += shlex.split(a.extra or "")
            lines.append(f"( cd {shlex.quote(d)} && {' '.join(shlex.quote(x) for x in args)} > run.log 2>&1 ) "
                         f"|| echo 'FAILED: {name} rep{k + 1} (see {d}/run.log)'")
    path = os.path.join(a.outdir, "run_all.sh")
    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    os.chmod(path, 0o755)
    print(f"wrote {path}", file=sys.stderr)


# ---------------------------------------------------------------- summarize
def read_tsv(path):
    if not path or not os.path.exists(path):
        return []
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def score(rep_dir):
    t = json.load(open(os.path.join(rep_dir, "truth.json")))
    res = os.path.join(rep_dir, "results", "report")
    row = {"scenario": t["scenario"], "replicate": t["replicate"], "finished": os.path.exists(os.path.join(res, "summary_verdicts.tsv"))}
    if not row["finished"]:
        return row
    # topology: first-diverging population of each fitted trio (rank-1 row per set)
    ranks = [r for r in read_tsv(os.path.join(res, "topology_ranking.tsv")) if str(r.get("rank")) == "1"]
    ok = n = 0
    for r in ranks:
        trio = r["set_id"].split("-")
        truth_first = first_diverging(trio, t["events"])
        if truth_first is None:
            continue
        n += 1
        ok += r.get("ancestral_lineage") == truth_first
    row["topology_trios"] = n
    row["topology_correct"] = ok / n if n else None
    # origin
    for r in read_tsv(os.path.join(res, "origin_estimates.tsv")):
        key = "origin_" + ("psi" if "ψ" in r.get("evidence", "") or "psi" in r.get("evidence", "").lower() else "cline")
        row[key] = r.get("nearest_population")
        row[key + "_correct"] = r.get("nearest_population") == t["root"]
    # dating of the focal split (all sets that fitted the pair)
    a, b = t["focal_pair"]
    ps = [float(r["p_after_threshold"]) for r in read_tsv(os.path.join(res, "split_timeline.tsv"))
          if set(r["pair"].split("|")) == {a, b} and r.get("p_after_threshold") not in (None, "")]
    if ps and t["focal_after_threshold"] is not None:
        p = sum(ps) / len(ps)
        row["focal_p_after"] = p
        call = "after" if p >= 0.95 else "before" if p <= 0.05 else "uncertain"
        row["focal_call"] = call
        row["focal_correct"] = call == ("after" if t["focal_after_threshold"] else "before")
    # founder size of the most bottlenecked population (from the report's founder-event verdicts)
    bp = t.get("bottleneck_pop")
    if bp:
        import re
        fr = []
        for r in read_tsv(os.path.join(res, "summary_verdicts.tsv")):
            m = re.search(rf"founder event {re.escape(bp)} from .*?founding size ([\d.]+)%", r["finding"])
            if m:
                fr.append(float(m.group(1)) / 100)
            elif re.search(rf"{re.escape(bp)} from .*? is smaller than its source .*does not grow", r["finding"]):
                row["bottleneck_small_no_growth"] = True
        if fr:
            row["bottleneck_founder_estimate"] = sum(fr) / len(fr)
            row["bottleneck_detected"] = row["bottleneck_founder_estimate"] < 0.5
        elif row.get("bottleneck_small_no_growth"):
            row["bottleneck_detected"] = False   # small, but the model shows no founding-then-growth
    row["truth_root"] = t["root"]
    row["truth_focal_years"] = t["focal_split_years"]
    row["truth_focal_after"] = t["focal_after_threshold"]
    return row


def mean(xs):
    xs = [x for x in xs if x is not None]
    return sum(xs) / len(xs) if xs else None


def cmd_summarize(a):
    rows = [score(os.path.dirname(p)) for p in sorted(glob.glob(os.path.join(a.outdir, "*", "rep*", "truth.json")))]
    if not rows:
        sys.exit(f"no replicates under {a.outdir}")
    cols = sorted({k for r in rows for k in r}, key=lambda k: (k not in ("scenario", "replicate", "finished"), k))
    with open(os.path.join(a.outdir, "power_replicates.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", restval="")
        w.writeheader()
        w.writerows(rows)
    summ = []
    for sc in dict.fromkeys(r["scenario"] for r in rows):
        rs = [r for r in rows if r["scenario"] == sc]
        done = [r for r in rs if r["finished"]]
        f = lambda key: mean([1.0 if r.get(key) else 0.0 for r in done if key in r])   # noqa: E731
        summ.append({
            "scenario": sc, "replicates": len(rs), "finished": len(done),
            "topology_correct": mean([r.get("topology_correct") for r in done]),
            "origin_psi_correct": f("origin_psi_correct"), "origin_cline_correct": f("origin_cline_correct"),
            "focal_split_correct": f("focal_correct"),
            "focal_uncertain": mean([1.0 if r.get("focal_call") == "uncertain" else 0.0 for r in done if "focal_call" in r]),
            "focal_mean_p_after": mean([r.get("focal_p_after") for r in done]),
            "bottleneck_detected": f("bottleneck_detected"),
        })
    with open(os.path.join(a.outdir, "power_summary.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summ[0]), delimiter="\t")
        w.writeheader()
        w.writerows(summ)
    fmt = lambda v: "–" if v is None else (f"{v:.2f}" if isinstance(v, float) else str(v))   # noqa: E731
    with open(os.path.join(a.outdir, "power_summary.md"), "w") as fh:
        fh.write("| " + " | ".join(summ[0]) + " |\n|" + "---|" * len(summ[0]) + "\n")
        for s in summ:
            fh.write("| " + " | ".join(fmt(v) for v in s.values()) + " |\n")
    print(open(os.path.join(a.outdir, "power_summary.md")).read())


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(required=True)
    s = sub.add_parser("simulate")
    s.add_argument("--scenarios", default=os.path.join(HERE, "scenarios.yml"))
    s.add_argument("--replicates", type=int, default=5)
    s.add_argument("--outdir", required=True)
    s.add_argument("--seed", type=int, default=1)
    s.add_argument("--pipeline", default=PIPELINE)
    s.add_argument("--profile", default="conda", help="nextflow profile(s) for the runs, e.g. slurm,singularity")
    s.add_argument("--extra", default="", help="extra pipeline options for every run, e.g. '--gadma_repeats 8'")
    s.set_defaults(func=cmd_simulate)
    m = sub.add_parser("summarize")
    m.add_argument("--outdir", required=True)
    m.set_defaults(func=cmd_summarize)
    a = ap.parse_args()
    a.func(a)


if __name__ == "__main__":
    np.seterr(all="ignore")
    main()
