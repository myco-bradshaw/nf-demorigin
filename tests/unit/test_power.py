"""Power study (power/power_study.py): truth derived from scenarios, and a tiny simulation."""
import gzip
import json
import os
import sys

import pytest

msprime = pytest.importorskip("msprime")
yaml = pytest.importorskip("yaml")
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "power"))
import power_study as ps   # noqa: E402

EV_ASIA = [{"pop": "OUT", "from": "ASIA", "years": 300000}, {"pop": "NAM", "from": "ASIA", "years": 400},
           {"pop": "SAM", "from": "NAM", "years": 250}, {"pop": "AUS", "from": "ASIA", "years": 120}]
EV_AMER = [{"pop": "OUT", "from": "NAM", "years": 300000}, {"pop": "ASIA", "from": "NAM", "years": 20000},
           {"pop": "SAM", "from": "NAM", "years": 12000}, {"pop": "AUS", "from": "ASIA", "years": 120}]


def test_pair_split_and_root():
    assert ps.pair_split("ASIA", "NAM", EV_ASIA) == 400
    assert ps.pair_split("NAM", "SAM", EV_ASIA) == 250
    assert ps.pair_split("AUS", "SAM", EV_ASIA) == 400
    ing = ["ASIA", "NAM", "SAM", "AUS"]
    assert ps.root_of([e for e in EV_ASIA if e["pop"] != "OUT"], ing) == "ASIA"
    assert ps.root_of([e for e in EV_AMER if e["pop"] != "OUT"], ing) == "NAM"


def test_trio_topology_does_not_separate_origins():
    # (ASIA,(NAM,SAM)) under both an Asian and an American origin: topology alone cannot tell them apart
    assert ps.first_diverging(["ASIA", "NAM", "SAM"], EV_ASIA) == "ASIA"
    assert ps.first_diverging(["ASIA", "NAM", "SAM"], EV_AMER) == "ASIA"
    assert ps.first_diverging(["AUS", "NAM", "SAM"], EV_ASIA) == "AUS"


def test_tiny_simulation(tmp):
    cfg = yaml.safe_load(open(os.path.join(os.path.dirname(ps.__file__), "scenarios.yml")))
    cfg["genome"] = {"chromosomes": 1, "length": 100000, "recombination_rate": 1e-8}
    sc = cfg["scenarios"]["asia_origin_human"]
    t = ps.simulate(cfg, "asia_origin_human", sc, 1, str(tmp / "rep"), seed=3)
    assert t["root"] == "ASIA" and t["focal_after_threshold"] is True and t["bottleneck_pop"] == "AUS"
    with gzip.open(tmp / "rep" / "sim.vcf.gz", "rt") as fh:
        header = next(l for l in fh if l.startswith("#CHROM")).rstrip().split("\t")
    n = sum(d["n"] + len(d.get("historical") or []) for d in cfg["design"].values())
    assert len(header) - 9 == n and t["n_snps"] > 50
    years = (tmp / "rep" / "sample_years.csv").read_text()
    assert "NAM_h0_1904,1904" in years
    assert json.loads((tmp / "rep" / "truth.json").read_text())["focal_pair"] == ["ASIA", "NAM"]
