#!/usr/bin/env python3
"""Test data for the old-specimen sensitivity analysis: take the simulated VCF, give
alleles real bases, mark four P1 specimens as collected in 1905 and add postmortem-damage
style private singletons (C>T / G>A) to them. Writes damage.vcf.gz and sample_years.csv."""
import gzip
import os
import random
import sys

d = sys.argv[1] if len(sys.argv) > 1 else "tests/data"
r = random.Random(11)
pm = dict(l.split() for l in open(os.path.join(d, "popmap.txt")) if l.strip())
p1 = [s for s, p in pm.items() if p == "P1"]
old = p1[:4]
lines, names, old_idx = [], None, None
with gzip.open(os.path.join(d, "sim.vcf.gz"), "rt") as fh:
    for line in fh:
        if line.startswith("##"):
            lines.append(line)
            continue
        f = line.rstrip("\n").split("\t")
        if line.startswith("#CHROM"):
            names = f[9:]
            lines.append(line)
            continue
        ref = r.choice("ACGT")
        f[3], f[4] = ref, r.choice([b for b in "ACGT" if b != ref])
        if old_idx is None:
            old_idx = [names.index(s) + 9 for s in old]
        # realistic damage also miscalls old specimens at existing variable sites:
        # an ancestral C (or G) read as T (or A) turns 0|0 into 0|1 when ALT is the damage base
        if (f[3], f[4]) in (("C", "T"), ("G", "A")):
            for k in old_idx:
                if f[k] == "0|0" and r.random() < 0.15:
                    f[k] = "0|1"
        lines.append("\t".join(f) + "\n")
body = lines[[i for i, l in enumerate(lines) if l.startswith("#CHROM")][0] + 1:]
head = lines[:len(lines) - len(body)]
positions = {int(l.split("\t")[1]) for l in body}
extra = []
for s in old:
    k = names.index(s)
    added = 0
    while added < 1500:
        pos = r.randint(1, 19_999_999)
        if pos in positions:
            continue
        positions.add(pos)
        ref, alt = r.choice([("C", "T"), ("G", "A")])
        gts = ["0|0"] * len(names)
        gts[k] = "0|1"
        extra.append(f"chr1\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT\t" + "\t".join(gts) + "\n")
        added += 1
body = sorted(body + extra, key=lambda l: int(l.split("\t")[1]))
with gzip.open(os.path.join(d, "damage.vcf.gz"), "wt") as fh:
    fh.writelines(head + body)
with open(os.path.join(d, "sample_years.csv"), "w") as fh:
    fh.write("sample,year\n")
    for s in names:
        fh.write(f"{s},{1905 if s in old else ('N/A' if s.startswith('OUT') else r.randint(1985, 2024))}\n")
print("old (damaged) specimens:", old)
