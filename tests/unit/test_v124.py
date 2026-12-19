"""v1.24: temporal-signal step (rate per year from collection years) and the default mutation rate."""
import argparse
import csv
import json
import os
import subprocess
import sys

import numpy as np
import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
BIN = os.path.join(ROOT, "bin")
sys.path.insert(0, BIN)


def simulate(tmp, years_back, mu, L, n_anc, split, seed, pop_of=lambda i: f"P{i % 2}"):
    msprime = pytest.importorskip("msprime")
    dem = msprime.Demography()
    for n in ("anc", "IN", "OUT"):
        dem.add_population(name=n, initial_size=n_anc)
    dem.add_population_split(time=split, derived=["IN", "OUT"], ancestral="anc")
    samples = [msprime.SampleSet(1, population="IN", time=t, ploidy=2) for t in years_back] + \
              [msprime.SampleSet(2, population="OUT", ploidy=2)]
    ts = msprime.sim_ancestry(samples=samples, demography=dem, sequence_length=L, recombination_rate=1e-8,
                              random_seed=seed)
    mts = msprime.sim_mutations(ts, rate=mu, random_seed=seed + 1, model=msprime.JC69())
    names = [f"S{i}" for i in range(len(years_back))] + ["O1", "O2"]
    vcf = tmp / "x.vcf"
    with open(vcf, "w") as fh:
        mts.write_vcf(fh, individual_names=names)
    (tmp / "pm.txt").write_text("".join(f"S{i}\t{pop_of(i)}\n" for i in range(len(years_back))) + "O1\tOUT\nO2\tOUT\n")
    (tmp / "yrs.csv").write_text("sample,year\n" + "".join(f"S{i},{3000 - t}\n" for i, t in enumerate(years_back)))
    return vcf


def run_ts(tmp, vcf, L, rate_range):
    out = tmp / "ts"
    r = subprocess.run([sys.executable, os.path.join(BIN, "temporal_signal.py"), "--vcf", vcf, "--popmap", tmp / "pm.txt",
                        "--years", tmp / "yrs.csv", "--outgroup", "OUT", "--callable-bp", str(L),
                        "--rate-range", rate_range, "--bootstrap", "200", "--permutations", "300", "--out", out],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return json.load(open(str(out) + ".json"))


def test_temporal_signal_recovers_a_known_rate(tmp_path):
    # generation time 1 year: rate per year = mutation rate per generation
    L, mu = 10_000_000, 1e-7
    res = run_ts(tmp_path, simulate(tmp_path, list(range(0, 1000, 50)), mu, L, 300, 3000, 5), L, "1e-8,1e-6")
    assert res["usable"], res["verdict"]
    assert res["rate_ci95"][0] < mu * 1.15 and res["rate_ci95"][1] > mu * 0.85
    assert 0.8 * mu < res["rate_per_site_per_year"] < 1.2 * mu
    assert res["fast_end_ruled_out"] and res["slow_end_ruled_out"]
    assert len(res["rate_bootstrap_draws"]) >= 100


def test_temporal_signal_without_clock_still_bounds_the_rate(tmp_path):
    # 120 years at a slow rate: no detectable clock, but fast rates are ruled out
    L = 10_000_000
    years = [0, 10, 20, 40, 60, 80, 100, 120, 0, 30, 90, 110]
    res = run_ts(tmp_path, simulate(tmp_path, years, 1e-9, L, 5000, 20000, 3), L, "2e-9,8e-8")
    assert not res["usable"]
    assert "no usable clock" in res["verdict"]
    assert res["rate_ci95"][1] < 8e-8 and res["fast_end_ruled_out"]


def test_temporal_signal_needs_a_span(tmp_path):
    L = 2_000_000
    res = run_ts(tmp_path, simulate(tmp_path, [0, 1, 2, 3], 1e-8, L, 1000, 5000, 7), L, "1e-9,1e-8")
    assert not res["usable"] and res["verdict"].startswith("not tested")


def _row(t=1000.0, lo=800.0, hi=1250.0):
    return {"set_id": "s", "pair": "A|B", "units_mode": "absolute", "time_units": "generations",
            "split_time": t, "ci95_low": lo, "ci95_high": hi}


def test_date_splits_with_rate_per_year():
    import make_report as mr
    r = _row()
    mr.date_splits([r], mu=2e-8, sampling_year=2000, rate_y=np.full(500, 4e-8))
    # years = t x mu / rate per year, no generation time
    assert r["years_median"] == pytest.approx(1000 * 2e-8 / 4e-8, rel=0.05)
    assert r["dating_rate"] == "temporal signal"
    assert "generations_low" not in r          # no generation time -> no generations from a per-year rate


def test_date_splits_cap_removes_fast_draws():
    import make_report as mr
    a, b = _row(), _row()
    mr.date_splits([a], mu=2e-8, mu_range=(2e-9, 4e-8), g_range=(0.5, 2), sampling_year=2000)
    notes = mr.date_splits([b], mu=2e-8, mu_range=(2e-9, 4e-8), g_range=(0.5, 2), sampling_year=2000, cap_y=1e-8)
    # removing fast rates makes the youngest dates older
    assert b["years_low"] > a["years_low"]
    assert "trimmed" in b["dating_rate"]
    assert any("removed" in n for n in notes)


def _args(tmp, ts, mode="auto", source="given"):
    p = tmp / "ts.json"
    p.write_text(json.dumps(ts))
    return argparse.Namespace(temporal_signal=str(p), dating_rate=mode, mutation_rate=2e-8, mutation_rate_source=source,
                              mutation_rate_range="3.7e-9,4.1e-8", generation_time=1.0, generation_time_range="0.5,2")


CLOCK = {"n_specimens": 20, "oldest_year": 1900, "newest_year": 2020, "year_span": 120, "slope_per_year": 1e-5,
         "slope_ci95": [5e-6, 2e-5], "p_date_randomisation": 0.001, "p_date_randomisation_within_populations": 0.01,
         "rate_per_site_per_year": 1e-8, "rate_ci95": [5e-9, 2e-8], "rate_upper_bound": 2e-8,
         "rate_bootstrap_draws": [1e-8] * 50, "usable": True, "verdict": "a clock"}
NOCLOCK = dict(CLOCK, usable=False, verdict="no usable clock (its 95% interval includes 0)", rate_ci95=[-1e-8, 3e-8],
               p_date_randomisation=0.4, range_note="rates above 3e-08 ... ruled out")


def test_choose_dating_rate_modes(tmp_path):
    import make_report as mr
    kw, notes, rows = mr.choose_dating_rate(_args(tmp_path, CLOCK))
    assert kw["rate_y"] and kw["cap_y"] is None and rows
    kw, notes, _ = mr.choose_dating_rate(_args(tmp_path, NOCLOCK))
    assert kw["rate_y"] is None and kw["cap_y"] == pytest.approx(3e-8)
    kw, notes, _ = mr.choose_dating_rate(_args(tmp_path, NOCLOCK, mode="temporal"))
    assert kw["g"] is None and kw["g_range"] is None
    kw, notes, _ = mr.choose_dating_rate(_args(tmp_path, CLOCK, mode="given"))
    assert kw["rate_y"] is None and kw["cap_y"] is None
    _, notes, _ = mr.choose_dating_rate(_args(tmp_path, CLOCK, source="default"))
    assert any("Baranova" in n for n, _k in notes)


def test_default_rate_range_is_consistent():
    """The default rate sits inside its range, and the schema and config agree."""
    import re
    cfg = open(os.path.join(ROOT, "nextflow.config")).read()
    mu = float(re.search(r"mutation_rate_default\s*=\s*([0-9.eE+-]+)", cfg).group(1))
    lo, hi = (float(x) for x in re.search(r"mutation_rate_default_range\s*=\s*'([^']+)'", cfg).group(1).split(","))
    assert lo < mu < hi
    schema = json.load(open(os.path.join(ROOT, "nextflow_schema.json")))
    props = {k: v for d in schema["$defs"].values() for k, v in d["properties"].items()}
    assert props["mutation_rate_default"]["default"] == mu
    assert [float(x) for x in props["mutation_rate_default_range"]["default"].split(",")] == [lo, hi]


def _mask_population(vcf, out, pop_cols, frac, seed=1):
    """Set every sample of one population to missing at a share of the SNPs (a region not callable there)."""
    rng = np.random.default_rng(seed)
    n = 0
    with open(vcf) as fi, open(out, "w") as fo:
        for line in fi:
            if line.startswith("#"):
                fo.write(line)
                continue
            f = line.rstrip("\n").split("\t")
            if rng.random() < frac:
                for c in pop_cols:
                    f[9 + c] = "./."
                n += 1
            fo.write("\t".join(f) + "\n")
    return n


def test_temporal_rate_counts_snps_under_the_callable_rules(tmp_path):
    L, mu = 10_000_000, 1e-7
    vcf = simulate(tmp_path, list(range(0, 1000, 50)), mu, L, 300, 3000, 5)
    p0 = [i for i in range(20) if i % 2 == 0]                 # population P0 (S0, S2, ...)
    masked = tmp_path / "masked.vcf"
    _mask_population(vcf, masked, p0, 0.3)
    # 30% of the genome is not callable in P0: CALLABLE_SITES would give about 0.7 L
    base = [sys.executable, os.path.join(BIN, "temporal_signal.py"), "--vcf", masked, "--popmap", tmp_path / "pm.txt",
            "--years", tmp_path / "yrs.csv", "--outgroup", "OUT", "--callable-bp", str(0.7 * L),
            "--bootstrap", "100", "--permutations", "100"]
    r = subprocess.run(base + ["--pop-call-rate", "0.5", "--out", tmp_path / "rules"], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    res = json.load(open(tmp_path / "rules.json"))
    # SNPs where P0 is uncalled are left out, as CALLABLE_SITES leaves those sites out of the length
    n_fail, n_pass = res["snps_failing_callable_rules"], res["snps_passing_callable_rules"]
    assert 0.25 < n_fail / (n_fail + n_pass) < 0.35
    assert 0.8 * mu < res["rate_per_site_per_year"] < 1.2 * mu
    # counting them against the shorter length (the 1.24.0 behaviour) would inflate the rate by about 1 / 0.7
    assert res["rate_per_site_per_year"] * (n_fail + n_pass) / n_pass > 1.3 * mu * 0.95


def test_temporal_snp_survival_and_refined_randomisation(tmp_path):
    L = 10_000_000
    vcf = simulate(tmp_path, list(range(0, 1000, 50)), 1e-7, L, 300, 3000, 5)
    (tmp_path / "refined.txt").write_text("".join(f"S{i}\tL{i % 4}\n" for i in range(20)))
    base = [sys.executable, os.path.join(BIN, "temporal_signal.py"), "--vcf", vcf, "--popmap", tmp_path / "pm.txt",
            "--years", tmp_path / "yrs.csv", "--outgroup", "OUT", "--callable-bp", str(L),
            "--bootstrap", "100", "--permutations", "100"]
    subprocess.run(base + ["--out", tmp_path / "a"], check=True, capture_output=True)
    subprocess.run(base + ["--snp-survival", "0.5", "--perm-popmap", tmp_path / "refined.txt", "--out", tmp_path / "b"],
                   check=True, capture_output=True)
    a, b = json.load(open(tmp_path / "a.json")), json.load(open(tmp_path / "b.json"))
    # half the SNPs lost to site filters that keep every invariant site: the true rate is twice the counted one
    assert b["rate_per_site_per_year"] == pytest.approx(2 * a["rate_per_site_per_year"], rel=1e-9)
    assert a["randomisation_populations"] == "popmap" and b["randomisation_populations"] == "refined"


def test_temporal_rate_allows_for_sites_the_outgroup_misses(tmp_path):
    # the outgroup uncalled at 30% of sites: those sites stay in the callable length, but no SNP there is polarised
    L, mu = 10_000_000, 1e-7
    vcf = simulate(tmp_path, list(range(0, 1000, 50)), mu, L, 300, 3000, 5)
    masked = tmp_path / "og.vcf"
    _mask_population(vcf, masked, [20, 21], 0.3)
    r = subprocess.run([sys.executable, os.path.join(BIN, "temporal_signal.py"), "--vcf", masked, "--popmap",
                        tmp_path / "pm.txt", "--years", tmp_path / "yrs.csv", "--outgroup", "OUT", "--callable-bp",
                        str(L), "--bootstrap", "100", "--permutations", "100", "--out", tmp_path / "og"],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    res = json.load(open(tmp_path / "og.json"))
    assert res["ancestral_callable_fraction"] == pytest.approx(0.7, abs=0.03)
    assert 0.8 * mu < res["rate_per_site_per_year"] < 1.2 * mu


def _depth_artefact(vcf, out, mean_depth, rng, loss=0.5, low=8):
    """Add FORMAT/DP; at genotypes with DP < low, each derived allele (vs the outgroup O1/O2) is read as
    ancestral with probability `loss` (a reference-bias-like artefact of thin coverage)."""
    with open(vcf) as fi, open(out, "w") as fo:
        for line in fi:
            if line.startswith("##"):
                fo.write(line)
                continue
            if line.startswith("#"):
                fo.write('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">\n' + line)
                continue
            f = line.rstrip("\n").split("\t")
            og = f[9 + len(mean_depth)].replace("|", "/").split("/")[0]
            f[8] = "GT:DP"
            for k, md in enumerate(mean_depth):
                dp = int(rng.poisson(md))
                al = f[9 + k].replace("|", "/").split("/")
                if dp < low:
                    al = [og if (a != og and rng.random() < loss) else a for a in al]
                f[9 + k] = "/".join(al) + f":{dp}"
            for j in (len(mean_depth), len(mean_depth) + 1):
                f[9 + j] = f[9 + j].replace("|", "/") + ":30"
            fo.write("\t".join(f) + "\n")


def test_temporal_depth_check_catches_a_depth_artefact(tmp_path):
    pytest.importorskip("msprime")
    L = 10_000_000
    years_back = list(range(0, 120, 6))                     # 20 specimens, 1880-2000 (3000 - t in the year file)
    vcf = simulate(tmp_path, [0] * 20, 1e-8, L, 3000, 20000, 11)   # all contemporary: no clock at all
    (tmp_path / "yrs.csv").write_text("sample,year\n" + "".join(f"S{i},{2000 - t}\n" for i, t in enumerate(years_back)))
    rng = np.random.default_rng(4)
    # thinner coverage the older the specimen, with scatter so that year and depth can be told apart
    md = [max(3.0, 22 - 0.12 * t + rng.normal(0, 4)) for t in years_back]
    art = tmp_path / "art.vcf"
    _depth_artefact(vcf, art, md, rng)
    base = [sys.executable, os.path.join(BIN, "temporal_signal.py"), "--vcf", art, "--popmap", tmp_path / "pm.txt",
            "--years", tmp_path / "yrs.csv", "--outgroup", "OUT", "--callable-bp", str(L),
            "--bootstrap", "200", "--permutations", "200"]
    r = subprocess.run(base + ["--out", tmp_path / "a"], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    a = json.load(open(tmp_path / "a.json"))
    # the artefact makes a slope on year...
    assert a["slope_ci95"][0] > 0
    # ...which the depth check attributes to depth, so there is no clock
    dc = a["depth_check"]
    assert dc["checked"] and dc["depth_effect"]
    assert dc["slope_depth_adjusted_ci95"][0] <= 0
    assert not a["usable"] and "read depth" in a["verdict"]
    # a depth floor for old specimens removes the thin genotypes of those collected before 1950
    r = subprocess.run(base + ["--old-year", "1950", "--old-min-depth", "8", "--out", tmp_path / "b"],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    b = json.load(open(tmp_path / "b.json"))
    assert b["old_specimens"]["genotypes_masked"] > 0
    rows = list(csv.DictReader(open(tmp_path / "b_samples.tsv"), delimiter="\t"))
    assert all(int(x["genotypes_masked_low_depth"]) == 0 for x in rows if x["old"] == "False")
    assert b["slope_per_year"] < a["slope_per_year"]
    assert "not significant" in b["depth_check"]["verdict"]
