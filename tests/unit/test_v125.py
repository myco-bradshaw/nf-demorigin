"""v1.25: GADMA's ancestral-misidentification parameter for structure models (gadma_patched.py), used downstream."""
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


def test_patch_makes_p_misid_a_parameter():
    pytest.importorskip("gadma")
    r = subprocess.run([sys.executable, os.path.join(BIN, "gadma_patched.py"), "--check"], capture_output=True, text=True)
    assert r.returncode == 0, r.stdout + r.stderr
    assert "with patch=True" in r.stdout and "when not requested=False" in r.stdout


def test_patch_id_is_printed():
    r = subprocess.run([sys.executable, os.path.join(BIN, "gadma_patched.py"), "--patch-id"], capture_output=True, text=True)
    assert r.returncode == 0 and r.stdout.strip().startswith("demorigin-misid")


CODE = """import moments
def model_func(params, ns):
\tnu_1, t1, p_misid = params
\treturn fs
data = moments.Spectrum.from_file('x.fs')
ns = data.sample_sizes
p0 = [0.5, 0.2, {p}]
"""


def test_misid_estimate_reads_the_model_code(tmp_path):
    import summarize_gadma as sg
    y = tmp_path / "best_aic_model_demes_code.py.yml"
    y.write_text("x")
    assert sg.misid_estimate(str(y)) is None                       # no model code
    (tmp_path / "best_aic_model_moments_code.py").write_text(CODE.format(p=0.0734))
    assert sg.misid_estimate(str(y)) == pytest.approx(0.0734)
    (tmp_path / "best_aic_model_moments_code.py").write_text(CODE.replace(", p_misid", "").format(p=0.1))
    assert sg.misid_estimate(str(y)) is None                       # no p_misid among the parameters


def _fit_dir(tmp_path, p_true, write_value=True):
    """A GADMA-like output: a 2-deme graph, its moments code with p_misid, data with that misid, bootstraps."""
    demes = pytest.importorskip("demes")
    moments = pytest.importorskip("moments")
    b = demes.Builder(time_units="generations")
    b.add_deme("anc", epochs=[dict(start_size=10000, end_time=4000)])
    b.add_deme("A", ancestors=["anc"], epochs=[dict(start_size=15000)])
    b.add_deme("B", ancestors=["anc"], epochs=[dict(start_size=4000)])
    g = b.resolve()
    gd = tmp_path / "g_gadma"
    gd.mkdir()
    demes.dump(g, gd / "best_logLL_model_demes_code.py.yml")
    if write_value:
        (gd / "best_logLL_model_moments_code.py").write_text(
            "def model_func(params, ns):\n\tnu_1, nu_2, t1, p_misid = params\n\treturn fs\n"
            f"p0 = [1.5, 0.4, 0.2, {p_true}]\n")
    (gd / "GADMA.log").write_text("[p_misid: %.3f]\n" % p_true)
    m = moments.Spectrum.from_demes(g, sampled_demes=["A", "B"], sample_sizes=[8, 8], theta=40000)
    m = (1 - p_true) * m + p_true * moments.Numerics.reverse_array(m)
    rng = np.random.default_rng(2)

    def pois():
        return moments.Spectrum(rng.poisson(np.asarray(m.filled(0))), mask=m.mask, pop_ids=["A", "B"])
    pois().to_file(str(tmp_path / "d.fs"))
    (tmp_path / "boots").mkdir()
    for i in range(24):
        pois().to_file(str(tmp_path / "boots" / f"b{i:02d}.fs"))
    return gd


def test_godambe_ci_includes_p_misid(tmp_path):
    gd = _fit_dir(tmp_path, 0.06)
    r = subprocess.run([sys.executable, os.path.join(BIN, "gadma_ci.py"), "--gadma-dir", gd, "--criterion", "logLL",
                        "--fs", tmp_path / "d.fs", "--bootstrap-dir", tmp_path / "boots", "--pops", "A,B", "--fold",
                        "--out", tmp_path / "ci"], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    res = json.load(open(tmp_path / "ci.ci.json"))
    assert res["ancestral_misid_handling"].startswith("p_misid a free parameter")
    assert res["folded_for_ci"] is False and res["p_misid"] == pytest.approx(0.06)
    rows = list(csv.DictReader(open(tmp_path / "ci.ci.tsv"), delimiter="\t"))
    mis = [x for x in rows if x["kind"] == "misid"]
    assert len(mis) == 1 and float(mis[0]["value"]) == pytest.approx(0.06)
    if res["convergence"]["converged"]:
        assert float(mis[0]["ci95_low"]) < 0.06 < float(mis[0]["ci95_high"])


def test_misid_of_unknown_value_is_folded(tmp_path):
    gd = _fit_dir(tmp_path, 0.06, write_value=False)
    r = subprocess.run([sys.executable, os.path.join(BIN, "gadma_ci.py"), "--gadma-dir", gd, "--criterion", "logLL",
                        "--fs", tmp_path / "d.fs", "--bootstrap-dir", tmp_path / "boots", "--pops", "A,B", "--fold",
                        "--out", tmp_path / "ci"], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    res = json.load(open(tmp_path / "ci.ci.json"))
    assert res["folded_for_ci"] is True and res["p_misid"] is None


def test_recomputed_likelihood_applies_p_misid(tmp_path):
    import demes
    import moments
    import summarize_gadma as sg
    gd = _fit_dir(tmp_path, 0.06)
    g = demes.load(gd / "best_logLL_model_demes_code.py.yml")
    ll_mis, _, (model, data) = sg.recompute_ll(g, str(tmp_path / "d.fs"), ["A", "B"], misid=0.06)
    ll_none, _, _ = sg.recompute_ll(g, str(tmp_path / "d.fs"), ["A", "B"])
    assert not data.folded and ll_mis > ll_none + 10
    manual = moments.Spectrum.from_demes(g, sampled_demes=["A", "B"], sample_sizes=[8, 8])
    manual = 0.94 * manual + 0.06 * moments.Numerics.reverse_array(manual)
    assert ll_mis == pytest.approx(float(moments.Inference.ll_multinom(manual, data)))
    pol = sg.polarization_check(model, data, fitted=0.06)
    assert pol["signal"] == "fitted" and pol["p_misid_extra"] < 0.01
