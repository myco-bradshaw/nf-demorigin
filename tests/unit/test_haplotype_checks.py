"""bin/haplotype_checks.py on simulated histories with known answers: which populations crashed, which share one founding,
which specimen is two mixed ones."""
import json
import os
import sys

import numpy as np
import pytest

from conftest import run_script

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "bin"))
import haplotype_checks as hc  # noqa: E402

msprime = pytest.importorskip("msprime")
MB = 1_000_000


@pytest.fixture(scope="module")
def world(tmp_path_factory):
    """Base is large and old. X and Y descend from one crash 400 generations ago and split 300 ago; Z crashed on its own at
    the same time. One Y specimen is two mixed together."""
    d = tmp_path_factory.mktemp("hap")
    dem = msprime.Demography()
    for p, n in (("Base", 40_000), ("X", 20_000), ("Y", 20_000), ("Z", 20_000), ("XY", 20_000)):
        dem.add_population(name=p, initial_size=n)
    dem.add_population_split(time=300, derived=["X", "Y"], ancestral="XY")
    for p in ("XY", "Z"):
        dem.add_population_parameters_change(time=390, initial_size=8, population=p)
    dem.add_population_split(time=400, derived=["XY", "Z"], ancestral="Base")
    dem.sort_events()
    lines = []
    for k in range(6):
        ts = msprime.sim_ancestry({"Base": 5, "X": 4, "Y": 6, "Z": 4}, demography=dem, sequence_length=2 * MB,
                                  recombination_rate=1.5e-8, random_seed=11 + k)
        ts = msprime.sim_mutations(ts, rate=1.5e-8, random_seed=21 + k, model=msprime.BinaryMutationModel())
        for v in ts.variants():
            g = v.genotypes.reshape(-1, 2)
            if 0 < g.sum() < g.size:
                lines.append((k, int(v.site.position) + 1, g))
    names = [f"{p}{i}" for p, n in (("Base", 5), ("X", 4), ("Y", 6), ("Z", 4)) for i in range(n)]
    keep = [n for n in names if n != "Y5"]                       # Y5 is poured into Y4
    with open(d / "in.vcf", "w") as fh:
        fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(keep) + "\n")
        for k, pos, g in lines:
            out = []
            for n, a in zip(names, g):
                if n == "Y5":
                    continue
                if n == "Y4":
                    a = (min(a.min(), g[names.index("Y5")].min()), max(a.max(), g[names.index("Y5")].max()))
                out.append(f"{a[0]}/{a[1]}")
            fh.write(f"c{k}\t{pos}\t.\tA\tT\t.\t.\t.\tGT\t" + "\t".join(out) + "\n")
    (d / "popmap.txt").write_text("".join(f"{n}\t{n.rstrip('0123456789')}\n" for n in keep))
    return d


def checks(world, *extra):
    run_script("haplotype_checks.py", "--vcf", world / "in.vcf", "--popmap", world / "popmap.txt", "--mutation-rate", "0.000000015",
               "--out", world / "haplotype", *extra)
    return json.load(open(world / "haplotype_checks.json"))


def test_crashes_foundings_and_the_mixed_specimen(world):
    r = checks(world)
    assert r["baseline"] == "Base" and sorted(r["crashed"]) == ["X", "Y", "Z"]
    assert sorted(map(sorted, r["founding_groups"])) == [["X", "Y"], ["Z"]]
    assert r["flagged"].get("Y4") == "mixed" and "mixed" not in {f for s, f in r["flagged"].items() if s != "Y4"}
    for p in r["crashed"]:                                       # same crash time: the ratio stays inside the "similar" range
        assert hc.YOUNGER <= r["populations"][p]["age_vs_reference"] <= hc.OLDER
        assert "generations" not in r["populations"][p]          # no recombination rate, no age
    text = " ".join(t for _, t in r["findings"])
    assert "X and Y share one crash" in text and "Separate crashes, not one shared: X and Z" in text and "two individuals mixed" in text
    assert "no age in generations without a recombination rate" in text
    assert (world / "haplotype_checks.png").stat().st_size > 5000


def test_generations_with_a_recombination_rate(world):
    r = checks(world, "--recombination-rate", "1.5")
    for p in r["crashed"]:
        assert 400 / 2 < r["populations"][p]["generations"] < 400 * 2


def test_no_crash_is_not_invented(tmp_path):
    rng = np.random.default_rng(1)
    names = [f"{p}{i}" for p in "AB" for i in range(4)]
    with open(tmp_path / "in.vcf", "w") as fh:
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(names) + "\n")
        for i in range(8000):
            a = rng.random((8, 2)) < rng.uniform(.1, .9)
            fh.write(f"c1\t{1 + 150 * i}\t.\tA\tT\t.\t.\t.\tGT\t" + "\t".join(f"{int(x)}/{int(y)}" for x, y in a) + "\n")
    (tmp_path / "pm.txt").write_text("".join(f"{n} {n[0]}\n" for n in names))
    run_script("haplotype_checks.py", "--vcf", tmp_path / "in.vcf", "--popmap", tmp_path / "pm.txt", "--out", tmp_path / "h")
    r = json.load(open(tmp_path / "h_checks.json"))
    assert r["crashed"] == [] and r["flagged"] == {} and "No recent crash" in r["findings"][0][1]


def test_lone_mismatches_are_errors_between_specimens():
    pos = np.arange(1, 200_001, 1000)
    g = hc.Genome(pos, np.zeros(len(pos), int))
    used, opp = np.ones(len(pos), bool), np.zeros(len(pos), bool)
    opp[[50, 120]] = True                                        # 70 kb apart: errors
    assert g.share(opp, used, forgive=True)[0][3] == pytest.approx(100)
    opp[[121, 122, 123]] = True                                  # a run of mismatches: a real difference
    v, longest = g.share(opp, used, forgive=True)
    assert v[3] < 100 and longest == 120_000


def test_age_fit_recovers_a_known_crash():
    L = np.array(hc.LENGTHS) / 1000
    for lam in (0.01, 0.05):
        share, got = hc.fit_age(30 * hc.survival(lam * L))
        assert share == pytest.approx(30, rel=.05) and got == pytest.approx(lam, rel=.05)
