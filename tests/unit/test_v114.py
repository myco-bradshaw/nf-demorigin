"""1.14: genomic-length blocks, cline uncertainty, founder events only with growth, museum-sample bias
(simulation + correction of the dates)."""
import json
import types

import numpy as np
import pytest

from conftest import run_script


def test_blocks_by_genomic_length():
    from demorigin_tools import make_blocks
    data = {"chrom": np.array(["c1"] * 5 + ["c2"] * 2), "pos": np.array([10, 900, 1500, 2100, 2999, 5, 1200])}
    block, n = make_blocks(data, 1000)
    # c1: [0,1000) [1000,2000) [2000,3000) ; c2: [0,1000) [1000,2000)
    assert n == 5 and block.tolist() == [0, 0, 1, 2, 2, 3, 4]


def _cline_inputs(y):
    from demorigin_tools import dist_matrix, make_grid
    coords = {"A": (0.0, 0.0), "B": (0.0, 10.0), "C": (0.0, 20.0), "D": (0.0, 30.0), "E": (0.0, 40.0)}
    pops = list(coords)
    glat, glon = make_grid(coords, pops, 2.0, 4.0)
    return dist_matrix(glat, glon, coords, pops), np.asarray(y, float), glat, glon, pops, coords


def test_cline_uncertainty_permutation_and_loo():
    from demorigin_tools import cline_r, cline_uncertainty
    D, y, glat, glon, pops, coords = _cline_inputs([0.010, 0.008, 0.006, 0.004, 0.002])   # declines eastward
    best = int(np.argmin(cline_r(D, y)[0]))
    rng = np.random.default_rng(1)
    nb = 40
    per_block = {p: (rng.uniform(0.9, 1.1, nb) * v * 100, np.full(nb, 100.0)) for p, v in zip(pops, y)}
    a = types.SimpleNamespace(seed=1, bootstrap=30)
    u = cline_uncertainty(D, y, glat, glon, pops, coords, per_block, "He_snp_mean", best, a)
    assert u["permutations"] == 120 and u["permutation_exhaustive"]
    assert u["permutation_p"] <= 0.05                 # a clean monotone cline beats most orderings
    assert u["bootstrap_replicates"] == 30 and u["bootstrap_support_nearest"] >= 0.9
    assert len(u["leave_one_out"]) == 5
    # the same values in a non-spatial order: weak
    D2, y2, *_ = _cline_inputs([0.006, 0.010, 0.002, 0.008, 0.004])
    best2 = int(np.argmin(cline_r(D2, y2)[0]))
    u2 = cline_uncertainty(D2, y2, glat, glon, pops, coords, per_block, "He_snp_mean", best2, a)
    assert u2["permutation_p"] > u["permutation_p"]


def test_founder_event_needs_growth():
    pytest.importorskip("demes")
    import demes
    import summarize_gadma as sg
    b = demes.Builder(time_units="generations")
    b.add_deme("ANC", epochs=[dict(start_size=10000, end_time=500)])
    b.add_deme("AS", ancestors=["ANC"], epochs=[dict(start_size=10000)])
    b.add_deme("AU", ancestors=["ANC"], epochs=[dict(start_size=800)])                       # small, constant
    b.add_deme("AM", ancestors=["AS"], start_time=200, epochs=[dict(start_size=300, end_size=9000)])   # founded, grew
    _, splits, _ = sg.summarise_graph(b.resolve(), {"AS", "AU", "AM"})
    sp = {s_["child"]: s_ for s_ in splits}
    assert sp["AU"]["growth_after_founding"] == pytest.approx(1.0)
    assert sp["AM"]["growth_after_founding"] == pytest.approx(30.0)
    import make_report as mr
    rank = [{"set_id": "S", "rank": 1, "run_id": "r", "order_id": "o", "model_id": "m", "final_structure": "1,1,1",
             "migration": "no", "newick": "x", "delta_score": 0.0, "n_parameters": 5}]
    summ = [{"run_id": "r", "population_order": ["AS", "AU", "AM"], "demes": [], "splits": splits}]
    tests = {t["alternative"].split(" ")[0]: t for t in mr.model_tests(rank, summ) if t["test"] == "founder"}
    assert tests["AU"]["grew"] is False and tests["AM"]["grew"] is True


def test_dates_corrected_for_museum_bias():
    import make_report as mr
    row = {"set_id": "S", "pair": "A|B", "units_mode": "absolute", "time_units": "generations",
           "split_time": 500.0, "ci95_low": 450.0, "ci95_high": 550.0, "fit_issues": ""}
    museum = {("S", "A|B"): {"bias": 0.5, "draws": [0.5] * 20, "latest_year": 2020}}
    rows = [dict(row)]
    notes = mr.date_splits(rows, mu=1e-8, g=1.0, sampling_year=2000, threshold_year=1492, museum=museum)
    r = rows[0]
    # uncorrected: ~500 y before 2000 -> about 1500, mostly after 1492; corrected: split is twice as old
    assert r["years_median_corrected"] == pytest.approx(2 * r["years_median"], rel=0.02)
    assert r["p_after_threshold_corrected"] < 0.05 < r["p_after_threshold"]
    assert any("corrected for collection times" in n and "look younger" in n for n in notes)


def test_museum_bias_skips_relative_units(tmp, monkeypatch):
    monkeypatch.chdir(tmp)
    s = {"set_id": "S", "run_id": "S__a-b__m", "order_id": "a-b", "model_id": "m", "population_order": ["a", "b"],
         "ancestral_lineage": "a", "units_mode": "relative", "aic_model_score": 1.0}
    (tmp / "s.json").write_text(json.dumps(s))
    (tmp / "pm.txt").write_text("x\ta\n")
    (tmp / "y.csv").write_text("sample,year\nx,1900\n")
    (tmp / "S__a-b__m_gadma").mkdir()
    (tmp / "S__a-b.fs").write_text("")
    p = run_script("museum_bias.py", "--summaries", tmp / "s.json", "--gadma-dirs", tmp / "S__a-b__m_gadma",
                   "--fs", tmp / "S__a-b.fs", "--popmap", tmp / "pm.txt", "--years", tmp / "y.csv",
                   "--generation-time", 1, "--mutation-rate", 1e-8)
    out = json.loads(open("S.museum_bias.json").read())
    assert out["status"] == "skipped" and "absolute units" in out["reason"]
    assert p.returncode == 0


def test_bin_scripts_are_executable():
    """Nextflow calls bin/ scripts directly: a missing exec bit fails the task with exit 126."""
    import os
    import pathlib
    bindir = pathlib.Path(__file__).resolve().parents[2] / "bin"
    bad = [p.name for p in bindir.iterdir()
           if p.is_file() and p.read_bytes()[:2] == b"#!" and not os.access(p, os.X_OK)]
    assert not bad, f"not executable: {bad}"


def test_museum_bias_simulates_linear_and_year_models():
    """GADMA fits linear size changes and writes years when given a generation time; msprime needs neither."""
    pytest.importorskip("msprime")
    import demes
    import msprime
    from museum_bias import msprime_compatible
    b = demes.Builder(time_units="years", generation_time=2)
    b.add_deme("A", epochs=[dict(start_size=1000, end_time=400), dict(start_size=1000, end_size=5000, size_function="linear")])
    g = b.resolve().in_generations()
    assert g.time_units == "generations" and g["A"].epochs[1].start_time == pytest.approx(200)
    h = msprime_compatible(g, steps=4)
    sizes = [e.start_size for e in h["A"].epochs[1:]]
    assert sizes == pytest.approx([1500, 2500, 3500, 4500]) and h["A"].epochs[-1].end_time == 0
    msprime.Demography.from_demes(h)          # accepted
