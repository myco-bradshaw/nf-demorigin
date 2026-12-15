#!/usr/bin/env python3
"""Turn the clean simulated VCF into a 'raw-looking' VCF with known problems,
so the QC stage can be checked:
  * INFO/DP, FORMAT/DP and FORMAT/GQ added; ~5% genotypes with low GQ/DP
  * ~2% of sites with paralog-like excess depth
  * one clone (copy of P1 sample, 0.1% genotype noise)
  * one mislabelled sample (a P4 individual labelled P0 in the popmap)
  * one sample with ~70% missing data
  * one sample present in the VCF but absent from the popmap
Writes raw.vcf.gz and popmap_raw.txt next to the input."""
import gzip
import os
import random
import sys

d = sys.argv[1] if len(sys.argv) > 1 else "tests/data"
rng = random.Random(1)
pm = [l.split() for l in open(os.path.join(d, "popmap.txt")) if l.strip()]
pop = dict(pm)

with gzip.open(os.path.join(d, "sim.vcf.gz"), "rt") as fh, gzip.open(os.path.join(d, "raw.vcf.gz"), "wt") as out:
    for line in fh:
        if line.startswith("##"):
            if line.startswith("##FORMAT=<ID=GT"):
                out.write(line)
                out.write('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">\n')
                out.write('##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">\n')
                out.write('##INFO=<ID=DP,Number=1,Type=Integer,Description="Total depth">\n')
                continue
            out.write(line)
            continue
        f = line.rstrip("\n").split("\t")
        if line.startswith("#CHROM"):
            names = f[9:]
            src = names.index(next(s for s in names if pop.get(s) == "P1"))
            mis = next(s for s in names if pop.get(s) == "P4")
            sparse = next(s for s in reversed(names) if pop.get(s) == "P2")
            stray = next(s for s in reversed(names) if pop.get(s) == "P3")
            out.write("\t".join(f + ["P1_clone"]) + "\n")
            continue
        gts = f[9:] + [f[9 + src]]
        if rng.random() < 0.002:  # ~0.2% genotyping noise in the clone
            gts[-1] = rng.choice(["0|0", "0|1", "1|1"])
        paralog = rng.random() < 0.02
        new, tot = [], 0
        for k, g in enumerate(gts):
            dp = rng.randint(8, 20) * (3 if paralog else 1)
            gq = rng.randint(30, 99)
            if rng.random() < 0.05:
                dp, gq = rng.randint(1, 3), rng.randint(3, 15)
            if k < len(names) and names[k] == sparse and rng.random() < 0.7:
                g, dp, gq = "./.", 0, 0
            tot += dp
            new.append(f"{g}:{dp}:{gq}")
        f[7] = f"DP={tot}"
        f[8] = "GT:DP:GQ"
        out.write("\t".join(f[:9] + new) + "\n")

with open(os.path.join(d, "popmap_raw.txt"), "w") as fh:
    for s, p in pm:
        if s == stray:
            continue              # in VCF, not in popmap
        fh.write(f"{s}\t{'P0' if s == mis else p}\n")
    fh.write("P1_clone\tP1\n")
print(f"clone of {names[src]} -> P1_clone; mislabelled {mis} (P4 as P0); sparse {sparse}; unassigned {stray}")
