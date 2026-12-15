"""Sample-tree count of separate lineages per region (bin/introductions.py) on simulated introductions."""
import csv
import json
import os
import subprocess
import sys

import numpy as np
import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "bin"))


def simulate(path, two_sources):
    """Antilles founded once from Asia, or twice (from Asia and from Oceania); the last sample is haploid."""
    msprime = pytest.importorskip("msprime")
    dem = msprime.Demography()
    for n, size in (("OUT", 5000), ("A", 10000), ("B", 10000), ("X1", 1000), ("X2", 1000), ("ANC", 10000),
                    ("AB", 10000)):
        dem.add_population(name=n, initial_size=size)
    dem.add_population_split(time=200, derived=["X1"], ancestral="A")
    dem.add_population_split(time=150, derived=["X2"], ancestral="B" if two_sources else "A")
    dem.add_population_split(time=4000, derived=["A", "B"], ancestral="AB")
    dem.add_population_split(time=40000, derived=["OUT", "AB"], ancestral="ANC")
    dem.sort_events()
    ns = {"OUT": 3, "A": 5, "B": 5, "X1": 4, "X2": 4}
    lab = {"OUT": "OUTGROUP", "A": "Asia", "B": "Oceania", "X1": "Antilles", "X2": "Antilles"}
    rng = np.random.default_rng(1)
    names, rows = None, []
    for c in range(6):
        ts = msprime.sim_ancestry(samples=ns, demography=dem, sequence_length=2_000_000, recombination_rate=1e-8,
                                  random_seed=10 + c)
        ts = msprime.sim_mutations(ts, rate=1e-8, random_seed=100 + c, model=msprime.BinaryMutationModel())
        inds = list(ts.individuals())
        if names is None:
            pops = [ts.population(ts.node(i.nodes[0]).population).metadata["name"] for i in inds]
            names = [f"{p}_{i}" for i, p in enumerate(pops)]
        for v in ts.variants():
            g = v.genotypes
            row = [str(g[i.nodes[0]]) if k == len(inds) - 1 else
                   ("./." if rng.random() < 0.1 else f"{g[i.nodes[0]]}/{g[i.nodes[1]]}") for k, i in enumerate(inds)]
            rows.append(f"chr{c}\t{int(v.site.position) + 1}\t.\tA\tC\t50\tPASS\t.\tGT\t" + "\t".join(row))
    with open(path / "t.vcf", "w") as fh:
        fh.write("##fileformat=VCFv4.2\n" + "".join(f"##contig=<ID=chr{c},length=2000000>\n" for c in range(6)))
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(names) + "\n")
        fh.write("\n".join(rows) + "\n")
    with open(path / "popmap.txt", "w") as fh:
        fh.write("".join(f"{n}\t{lab[n.split('_')[0]]}\n" for n in names))


def run(path):
    names = [ln.split()[0] for ln in open(path / "popmap.txt")]
    with open(path / "years.csv", "w") as fh:          # X1 lineage collected from 1931, X2 from 1975
        fh.write("sample,year\n" + "".join(f"{n},{1931 + i if n.startswith('X1') else 1975 + i if n.startswith('X2') else 'N/A'}\n"
                                            for i, n in enumerate(names)))
    p = subprocess.run([sys.executable, os.path.join(ROOT, "bin", "introductions.py"), "--vcf", str(path / "t.vcf"),
                        "--years", str(path / "years.csv"),
                        "--popmap", str(path / "popmap.txt"), "--outgroup", "OUTGROUP", "--block-bp", "400000",
                        "--bootstrap", "40", "--out", str(path / "intro")],
                       capture_output=True, text=True, env=dict(os.environ, MPLBACKEND="Agg"))
    assert p.returncode == 0, p.stderr
    regions = {r["region"]: r for r in csv.DictReader(open(path / "intro_regions.tsv"), delimiter="\t")
               if r["snp_set"] == "all"}
    src = list(csv.DictReader(open(path / "intro_sample_sources.tsv"), delimiter="\t"))
    return regions, src, json.load(open(path / "intro_summary.json"))


def test_two_introductions_are_found(tmp_path):
    simulate(tmp_path, two_sources=True)
    regions, src, summary = run(tmp_path)
    ant = regions["Antilles"]
    assert ant["evidence"].startswith("strong") and int(ant["clades"]) >= 2
    # each Antilles sample is closest to the region it was founded from
    for r in src:
        if r["region"] == "Antilles":
            assert r["closest_other_region"] == ("Asia" if r["sample"].startswith("X1") else "Oceania"), r
    assert summary["rooting"] == "outgroup"
    # each lineage is dated against the region it came from, and bounded by its oldest specimen
    lin = {L["source"]: L for L in summary["lineages"]}
    assert set(lin) == {"Asia", "Oceania"} and all(L["fit"] for L in lin.values())
    assert lin["Asia"]["samples"].split()[0].startswith("X1") and lin["Asia"]["oldest_year"] < 1975 <= lin["Oceania"]["oldest_year"]
    sets = sorted((tmp_path / "intro_lineage_sets.txt").read_text().split())
    assert sets == sorted(f"{L['source']},{L['lineage']}" for L in summary["lineages"])
    relabel = dict(ln.split() for ln in open(tmp_path / "intro_lineage_popmap.txt"))
    assert {relabel[s] for s in relabel if s.startswith("X1")} == {lin["Asia"]["lineage"]}
    assert (tmp_path / "intro_tree.png").exists() and (tmp_path / "intro_tree.nwk").read_text().endswith(";\n")


def test_one_introduction_is_one_lineage(tmp_path):
    simulate(tmp_path, two_sources=False)
    regions, src, summary = run(tmp_path)
    assert regions["Antilles"]["evidence"] == "consistent with one lineage"
    assert not summary["lineages"] and not (tmp_path / "intro_lineage_sets.txt").exists()
    assert {r["closest_other_region"] for r in src if r["region"] == "Antilles"} == {"Asia"}


def test_neighbour_joining_recovers_an_additive_tree():
    import introductions as it
    # ((a:1,b:2):1,c:1,(d:1,e:1):2) -> pairwise distances are path lengths
    names = ["a", "b", "c", "d", "e"]
    D = np.array([[0, 3, 3, 5, 5], [3, 0, 4, 6, 6], [3, 4, 0, 4, 4], [5, 6, 4, 0, 2], [5, 6, 4, 2, 0]], float)
    tree, flag = it.root_tree(it.neighbour_joining(D, names), ["c"])
    sets = it.clade_sets(tree, frozenset("abde"))
    assert frozenset("ab") in sets.values() and frozenset("de") in sets.values() and flag == ""
