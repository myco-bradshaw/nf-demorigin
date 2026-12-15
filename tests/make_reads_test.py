#!/usr/bin/env python3
"""Simulate reads for the variant-calling test (-profile test_calling).

Three populations (P0 ancestral; P1, P2 split from it), 4 diploid samples each, on a random
2-contig reference. msprime gives the genealogy; reads are drawn from each sample's two haplotypes:

  * modern samples: 2x100 bp pairs, insert ~300 bp, 0.2% sequencing error;
  * historical samples (one each in P1 and P2, collected 1921 / 1935): molecules of ~35-120 bp, so
    both reads run into the adapter, plus postmortem deamination (C->T near 5' ends, G->A near 3'
    ends; 30% at the terminal base, decaying);
  * PCR duplicates: every molecule is read 1 + Poisson(0.3) times within its library;
  * P0_1 is one library sequenced on two lanes (two rows, same library: duplicates span the lanes);
  * P1_3 (historical) has two independent libraries (two rows, different library names);
  * P2_2 is contaminated: 25% of its molecules come from P0_0 (mixture check). Its truth genotypes
    are its own.

Writes into OUTDIR: reference.fa, reads/*.fastq.gz, samplesheet.csv, coords.csv and truth.vcf
(true genotypes, for checking the calls). Usage: python tests/make_reads_test.py tests/data/calling
"""
import argparse
import gzip
import math
import os
import random

import msprime

ADAPTER1 = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
ADAPTER2 = "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"
COMP = str.maketrans("ACGT", "TGCA")


def rc(s):
    return s.translate(COMP)[::-1]


def demography():
    d = msprime.Demography()
    d.add_population(name="P0", initial_size=10000)
    d.add_population(name="P1", initial_size=3000)
    d.add_population(name="P2", initial_size=2000)
    d.add_population(name="ANC", initial_size=10000)
    d.add_population_split(time=2000, derived=["P2"], ancestral="P0")
    d.add_population_split(time=4000, derived=["P0", "P1"], ancestral="ANC")
    d.sort_events()
    return d


def mutate_errors(seq, rate, rng):
    s = list(seq)
    for i in range(len(s)):
        if rng.random() < rate:
            s[i] = rng.choice([b for b in "ACGT" if b != s[i]])
    return "".join(s)


def damage(frag, rng, peak=0.3, decay=2.0):
    """Deamination on a double-stranded library: C->T near the 5' end, G->A near the 3' end."""
    s = list(frag)
    L = len(s)
    for i in range(min(15, L)):
        p = peak * math.exp(-i / decay)
        if s[i] == "C" and rng.random() < p:
            s[i] = "T"
        j = L - 1 - i
        if s[j] == "G" and rng.random() < p:
            s[j] = "A"
    return "".join(s)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("outdir")
    ap.add_argument("--contig-len", type=int, default=60000)
    ap.add_argument("--contigs", type=int, default=2)
    ap.add_argument("--n", type=int, default=4, help="diploid samples per population")
    ap.add_argument("--depth", type=float, default=10.0)
    ap.add_argument("--mu", type=float, default=1e-7)
    ap.add_argument("--seed", type=int, default=7)
    a = ap.parse_args()
    rng = random.Random(a.seed)
    os.makedirs(os.path.join(a.outdir, "reads"), exist_ok=True)

    pops = ["P0", "P1", "P2"]
    samples = [f"{p}_{i}" for p in pops for i in range(a.n)]
    historical = {"P1_3": 1921, "P2_3": 1935}
    contigs = [f"ctg{c + 1}" for c in range(a.contigs)]
    ref = {c: "".join(rng.choice("ACGT") for _ in range(a.contig_len)) for c in contigs}
    with open(os.path.join(a.outdir, "reference.fa"), "w") as fh:
        for c in contigs:
            fh.write(f">{c}\n")
            for i in range(0, a.contig_len, 60):
                fh.write(ref[c][i:i + 60] + "\n")

    # haplotypes per sample: reference with derived alleles at sites carried by that genome
    haps = {s: {c: [list(ref[c]), list(ref[c])] for c in contigs} for s in samples}
    truth = []
    for ci, c in enumerate(contigs):
        ts = msprime.sim_ancestry(samples={p: a.n for p in pops}, demography=demography(), ploidy=2,
                                  sequence_length=a.contig_len, recombination_rate=1e-8,
                                  random_seed=a.seed + ci, discrete_genome=True)
        ts = msprime.sim_mutations(ts, rate=a.mu, random_seed=a.seed + ci, discrete_genome=True,
                                   model=msprime.BinaryMutationModel())
        node_sample = {}
        for ind in ts.individuals():
            pop = ts.population(ts.node(ind.nodes[0]).population).metadata["name"]
            k = sum(1 for v in node_sample.values() if v[0].startswith(pop)) // 2
            for h, nd in enumerate(ind.nodes):
                node_sample[nd] = (f"{pop}_{k}", h)
        for var in ts.variants():
            if len(set(var.genotypes)) < 2 or len(var.site.mutations) != 1:
                continue
            pos = int(var.site.position)
            rb = ref[c][pos]
            alt = rng.choice([b for b in "ACGT" if b != rb])
            gts = {}
            for nd, g in zip(ts.samples(), var.genotypes):
                s, h = node_sample[nd]
                if g:
                    haps[s][c][h][pos] = alt
                gts.setdefault(s, [0, 0])[h] = int(g)
            truth.append((c, pos + 1, rb, alt, gts))
    with open(os.path.join(a.outdir, "truth.vcf"), "w") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        for c in contigs:
            fh.write(f"##contig=<ID={c},length={a.contig_len}>\n")
        fh.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples) + "\n")
        for c, pos, rb, alt, gts in sorted(truth, key=lambda t: (t[0], t[1])):
            fh.write(f"{c}\t{pos}\t.\t{rb}\t{alt}\t.\tPASS\t.\tGT\t"
                     + "\t".join(f"{gts[s][0]}/{gts[s][1]}" for s in samples) + "\n")

    def write_unit(name, pairs):
        with gzip.open(os.path.join(a.outdir, "reads", f"{name}_R1.fastq.gz"), "wt", compresslevel=9) as f1, \
             gzip.open(os.path.join(a.outdir, "reads", f"{name}_R2.fastq.gz"), "wt", compresslevel=9) as f2:
            for k, (r1, r2) in enumerate(pairs):
                f1.write(f"@{name}:{k}/1\n{r1}\n+\n{'I' * len(r1)}\n")
                f2.write(f"@{name}:{k}/2\n{r2}\n+\n{'I' * len(r2)}\n")

    def poisson(lam):
        k, p, L = 0, 1.0, math.exp(-lam)
        while True:
            p *= rng.random()
            if p < L:
                return k
            k += 1

    def library(s, depth):
        """Molecules of one library at the given unique depth, each read 1 + Poisson(0.3) times."""
        hist = s in historical
        pairs, bases = [], 0
        while bases < depth * total:
            src = "P0_0" if (s == "P2_2" and rng.random() < 0.25) else s     # contamination
            c = rng.choice(contigs)
            h = rng.randrange(2)
            if hist:
                L = max(30, min(int(rng.lognormvariate(math.log(60), 0.35)), 140))
            else:
                L = max(200, int(rng.gauss(300, 30)))
            st = rng.randrange(0, a.contig_len - L)
            frag = "".join(haps[src][c][h][st:st + L])
            if rng.random() < 0.5:
                frag = rc(frag)
            if hist:
                frag = damage(frag, rng)
            r1 = (frag + ADAPTER1 + "A" * 100)[:100]
            r2 = (rc(frag) + ADAPTER2 + "A" * 100)[:100]
            for _ in range(1 + poisson(0.3)):
                pairs.append((mutate_errors(r1, 0.002, rng), mutate_errors(r2, 0.002, rng)))
            bases += min(L, 200)
        return pairs

    rows = []
    total = a.contig_len * len(contigs)
    for s in samples:
        if s == "P0_1":     # one library, two lanes: copies of a molecule land on either lane
            pr = library(s, a.depth)
            rng.shuffle(pr)
            half = len(pr) // 2
            units = [(f"{s}_L1", pr[:half], "P0_1_lib1"), (f"{s}_L2", pr[half:], "P0_1_lib1")]
        elif s == "P1_3":   # two independent libraries
            units = [(f"{s}_libA", library(s, a.depth / 2), "P1_3_libA"),
                     (f"{s}_libB", library(s, a.depth / 2), "P1_3_libB")]
        else:
            units = [(s, library(s, a.depth), "")]
        for name, pr, lib in units:
            write_unit(name, pr)
            yr = historical.get(s, 2010 + samples.index(s) % 12)
            # P1_3 is marked explicitly; P2_3 is left to the year (< --old_sample_year)
            ih = "true" if s == "P1_3" else ("" if s == "P2_3" else "false")
            rows.append([s, s.split("_")[0], f"reads/{name}_R1.fastq.gz", f"reads/{name}_R2.fastq.gz", "", ih, str(yr),
                         lib, ""])
    with open(os.path.join(a.outdir, "samplesheet.csv"), "w") as fh:
        fh.write("sample,population,fastq_1,fastq_2,bam,is_historical,year,library,gvcf\n")
        for r in rows:
            fh.write(",".join(r) + "\n")
    with open(os.path.join(a.outdir, "coords.csv"), "w") as fh:
        fh.write("population,latitude,longitude\nP0,10.0,100.0\nP1,15.0,110.0\nP2,25.0,120.0\n")
    print(f"{len(truth)} SNPs, {len(samples)} samples ({len(historical)} historical) -> {a.outdir}")


if __name__ == "__main__":
    main()
