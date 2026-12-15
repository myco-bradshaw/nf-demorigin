#!/usr/bin/env python3
"""Simulate a serial-founder range expansion (P0 -> P1 -> ... -> P4) with
stepping-stone migration plus an outgroup, write a diploid VCF, popmap and
coordinates. The true origin is P0 at (40.0, -100.0)."""
import argparse
import gzip
import os

import demes
import msprime

ap = argparse.ArgumentParser()
ap.add_argument("--outdir", default="tests/data")
ap.add_argument("--n", type=int, default=10, help="diploid samples per population")
ap.add_argument("--seq-len", type=float, default=2e7)
ap.add_argument("--seed", type=int, default=7)
a = ap.parse_args()
os.makedirs(a.outdir, exist_ok=True)

b = demes.Builder(time_units="generations")
b.add_deme("ANC", epochs=[dict(start_size=10000, end_time=40000)])
b.add_deme("OUT", ancestors=["ANC"], epochs=[dict(start_size=10000)])
b.add_deme("P0", ancestors=["ANC"], epochs=[dict(start_size=10000)])
t, prev = 4000, "P0"
for i in range(1, 5):
    name = f"P{i}"
    b.add_deme(name, ancestors=[prev], start_time=t, epochs=[dict(start_size=600, end_size=4000 - 500 * i)])
    b.add_migration(demes=[prev, name], rate=2e-4, start_time=t)
    prev, t = name, t - 700
g = b.resolve()
demes.dump(g, os.path.join(a.outdir, "truth.demes.yml"))

pops = ["P0", "P1", "P2", "P3", "P4"]
samples = {p: a.n for p in pops}
samples["OUT"] = 3
ts = msprime.sim_ancestry(samples=samples, demography=msprime.Demography.from_demes(g),
                          sequence_length=a.seq_len, recombination_rate=1e-8, random_seed=a.seed)
ts = msprime.sim_mutations(ts, rate=1.5e-8, random_seed=a.seed, model=msprime.BinaryMutationModel())
names, popmap = [], []
for ind in ts.individuals():
    pop = ts.population(ts.node(ind.nodes[0]).population).metadata["name"]
    nm = f"{pop}_{ind.id}"
    names.append(nm)
    popmap.append(f"{nm}\t{pop}\n")
with gzip.open(os.path.join(a.outdir, "sim.vcf.gz"), "wt") as fh:
    ts.write_vcf(fh, individual_names=names, contig_id="chr1")
open(os.path.join(a.outdir, "popmap.txt"), "w").writelines(popmap)
with open(os.path.join(a.outdir, "coords.csv"), "w") as fh:
    fh.write("population,latitude,longitude\n")
    for i, p in enumerate(pops):
        fh.write(f"{p},{40.0 + 0.8 * i},{-100.0 + 3.0 * i}\n")
import random
rng = random.Random(a.seed)
pc = {p: (40.0 + 0.8 * i, -100.0 + 3.0 * i) for i, p in enumerate(pops)}
with open(os.path.join(a.outdir, "sample_coords.csv"), "w") as fh:
    fh.write("sample,latitude,longitude\n")
    for line in popmap:
        smp, pop = line.split()
        if pop in pc:  # jitter specimens around their population location
            fh.write(f"{smp},{pc[pop][0] + rng.uniform(-.4, .4):.4f},{pc[pop][1] + rng.uniform(-.4, .4):.4f}\n")
print("sites:", ts.num_sites)
