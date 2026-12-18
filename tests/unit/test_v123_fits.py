"""v1.23: extra GADMA repeat batches, misidentification handling, residual regions, polarization check,
founder tests, and per-bp diversity of refined populations."""
import json
import os
import subprocess
import sys

import numpy as np
import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
BIN = os.path.join(ROOT, "bin")
sys.path.insert(0, BIN)


def fake_gadma(d, lls, best_name="best_logLL_model_demes_code.py.yml", tag="a"):
    """A GADMA 2.0.x output folder: numbered repeats and the result table of GADMA.log."""
    os.makedirs(d, exist_ok=True)
    rows = "\n".join(f"Run {i + 1}\t{ll:.2f}\t [Nanc = 1] [ model {tag}{i + 1} ]\t(theta = 1)\tphysical"
                     for i, ll in sorted(enumerate(lls), key=lambda x: -x[1]))
    open(os.path.join(d, "GADMA.log"), "w").write(
        "[000:00:01]\nAll best by log-likelihood models\nNumber\tlog-likelihood\tModel\tUnits\n" + rows + "\n\n--Finish pipeline--\n")
    for i, ll in enumerate(lls):
        os.makedirs(os.path.join(d, str(i + 1)), exist_ok=True)
        open(os.path.join(d, str(i + 1), "eval_file"), "w").write(f"0\t{ll}\n")
    open(os.path.join(d, best_name), "w").write(f"# best of {tag}\n")
    open(os.path.join(d, "runtime.tsv"), "w").write("100\t0\t0\n")


def gb(*args):
    return subprocess.run([sys.executable, os.path.join(BIN, "gadma_batches.py"), *map(str, args)],
                          capture_output=True, text=True)


def test_batches_merge_until_repeats_agree(tmp_path):
    import summarize_gadma as sg
    main, b2 = tmp_path / "x_gadma", tmp_path / "x_gadma_b2"
    fake_gadma(main, [-1000.0, -1100.0, -1200.0], tag="a")      # one repeat at its best
    assert gb("agree", main, "--min-agree", "3").stdout.split() == ["1", "3", "3"]
    fake_gadma(b2, [-995.0, -995.3, -1300.0], tag="b")          # a better optimum, found twice
    r = gb("merge", main, b2)
    assert r.returncode == 0, r.stderr
    assert sorted(os.listdir(main), key=lambda x: (len(x), x))[:6] == ["1", "2", "3", "4", "5", "6"]
    assert not b2.exists()
    assert "best of b" in open(main / "best_logLL_model_demes_code.py.yml").read()   # the better batch's model
    o = sg.parse_log(str(main))
    assert o["repeat_convergence"]["n_repeats"] == 6 and o["repeat_convergence"]["n_at_best"] == 2
    assert o["logLL_model_loglik"] == -995.0
    assert open(main / "runtime.tsv").read().split()[0] == "200"
    assert "batch" in open(main / "batches.tsv").read()
    assert (main / "GADMA_batch1.log").exists() and (main / "GADMA_batch2.log").exists()


def test_misid_detection(tmp_path):
    import summarize_gadma as sg
    d = tmp_path / "g"
    d.mkdir()
    (d / "best_logLL_model_moments_code.py").write_text("def model_func(params, ns):\n    nu_1, t1 = params\n")
    assert not sg.misid_fitted(str(d))
    (d / "best_logLL_model_moments_code.py").write_text("    nu_1, t1, p_misid = params\n")
    assert sg.misid_fitted(str(d))


def spectra(misid=0.0, mig=1.0, n=20000, seed=1):
    import moments
    rng = np.random.default_rng(seed)
    m = moments.Demographics2D.split_mig((1.5, 0.5, 0.3, 1.0), (12, 12))
    t = moments.Demographics2D.split_mig((1.5, 0.5, 0.3, mig), (12, 12))
    t = (1 - misid) * t + misid * moments.Numerics.reverse_array(t)
    d = moments.Spectrum(rng.poisson(np.ma.filled(t / t.sum() * n, 0)), mask=m.mask)
    return m, d


def test_polarization_check_and_regions():
    import moments
    import summarize_gadma as sg
    m, d = spectra()
    assert sg.polarization_check(m, d)["signal"] == "none"
    m, d = spectra(misid=0.06)
    pc = sg.polarization_check(m, d)
    assert pc["signal"] == "strong" and 0.04 < pc["p_misid"] < 0.08
    assert pc["fraction_abs_gt3_folded"] < pc["fraction_abs_gt3_unfolded"]
    r = moments.Inference.Anscombe_Poisson_residual(moments.Inference.optimally_scaled_sfs(m, d), d)
    reg = sg.region_residuals(r, False)
    assert reg["high-frequency derived"]["mean_residual"] > 0          # data exceed the model there
    assert sg.misfit_pattern(reg, False).startswith("high-frequency derived")
    m, d = spectra(mig=6.0)                                               # more gene flow than the model
    r = moments.Inference.Anscombe_Poisson_residual(moments.Inference.optimally_scaled_sfs(m, d), d)
    assert sg.misfit_pattern(sg.region_residuals(r, False), False).startswith("shared")
    assert sg.polarization_check(m, d.fold())["checked"] is False


@pytest.mark.parametrize("found,present,supported", [(1000, 20000, True), (6000, 6000, False)])
def test_founder_test(found, present, supported):
    import demes
    import moments
    import gadma_ci as gc
    import gadma_ci_refit as gr
    rng = np.random.default_rng(3)

    def graph(f, p):
        b = demes.Builder(time_units="generations")
        b.add_deme("anc", epochs=[dict(start_size=10000, end_time=2000)])
        b.add_deme("A", ancestors=["anc"], epochs=[dict(start_size=f, end_size=p, size_function="exponential")])
        b.add_deme("B", ancestors=["anc"], epochs=[dict(start_size=8000)])
        return b.resolve()
    ns = [10, 10]
    m = moments.Spectrum.from_demes(graph(found, present), sampled_demes=["A", "B"], sample_sizes=ns)
    data = moments.Spectrum(rng.poisson(np.ma.filled(m / m.sum() * 40000, 0)), mask=m.mask)
    boots = [moments.Spectrum(rng.poisson(np.ma.filled(data, 0)), mask=m.mask) for _ in range(12)]
    d0 = graph(found, present * 1.0001).asdict()
    params = gc.free_parameters(d0)
    assert [c[0] for c in gr.founder_candidates(d0, params)] == ["A"]
    u0 = np.log([p["value"] for p in params])
    ev = gc.Evaluator(d0, params, ["A", "B"], ns, False, 1)
    u1, ll1, _ = gr.optimise(ev, data, u0, list(range(len(params))), u0 - np.log(100), u0 + np.log(100), 100)
    ev.close()
    res = gr.founder_tests(d0, params, u1, ll1, data, boots, ["A", "B"], ns, False, 100, 100, 1, 0.01)
    assert len(res) == 1 and res[0]["supported"] is supported, res


def test_founder_support_text():
    import make_report as mr
    assert mr.founder_support({"p_value": 1e-6}, False, False, 5.0).startswith("size change supported")
    assert mr.founder_support({"p_value": 0.4}, False, False, 5.0).startswith("not supported")
    assert mr.founder_support({"p_value": 1e-6}, True, False, 5.0).startswith("unresolved")
    assert mr.founder_support(None, False, False, 1.0).startswith("no size change")
    assert mr.founder_support(None, False, False, 3.0).startswith("untested")


def test_model_shape_explains_parameter_counts():
    import make_report as mr
    run = {"demes": [{"name": "anc", "epochs": [{"size_function": "constant"}]},
                     {"name": "A", "epochs": [{"size_function": "exponential"}]}],
           "migrations": [{"rate": 1e-4}, {"rate": 0.0}]}
    assert mr.model_shape(run) == "anc constant; A exponential | 1 migration rate(s)"


def test_cline_per_bp_for_refined_populations(tmp_path):
    T = os.path.join(ROOT, "tests", "data")
    pm, pr, pb, cc = (tmp_path / x for x in ("pm.txt", "pr.tsv", "pb.tsv", "c.csv"))
    rows = [line.split() for line in open(os.path.join(T, "popmap.txt")) if line.strip()]
    split = lambda s, p: (("P1_L1" if s[-1] in "01234" else "P1_L2") if p == "P1" else p)   # noqa: E731
    pm.write_text("".join(f"{s}\t{split(s, p)}\n" for s, p in rows))
    pr.write_text("".join(sorted({f"{split(s, p)}\t{p}\n" for s, p in rows})))
    cc.write_text(open(os.path.join(T, "coords.csv")).read().rstrip() + "\nP1_L1,40.8,-97.0\nP1_L2,41.5,-96.0\n")
    pb.write_text("population\tcallable_bp\tpi_per_callable_bp\n"
                  + "".join(f"{p}\t1000000\t0.001\n" for p in sorted({p for _, p in rows})))
    out = tmp_path / "d"
    r = subprocess.run([sys.executable, os.path.join(BIN, "demorigin_tools.py"), "diversity", "--vcf",
                        os.path.join(T, "raw.vcf.gz"), "--popmap", pm, "--coords", cc, "--outgroup", "OUT",
                        "--per-bp", pb, "--pop-region", pr, "--bootstrap", "3", "--out", out],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    s = json.load(open(f"{out}_summary.json"))
    assert s["cline_statistic"] == "pi_per_callable_bp" and s.get("cline_statistic_note")
    assert all(np.isfinite(v["pi_per_callable_bp"]) for v in s["per_pop"].values())


def test_old_specimens_get_their_own_missingness_cap(tmp_path):
    """--max-sample-missing-old: old specimens above the general cap are kept (and listed), others are not."""
    import gzip
    T = os.path.join(ROOT, "tests", "data")
    # bcftools stats -s - (PSC lines) written from the VCF: hom-ref, hom-alt, het and missing per sample
    names, cnt = None, None
    with gzip.open(os.path.join(T, "raw.vcf.gz"), "rt") as fh:
        for line in fh:
            if line.startswith("#CHROM"):
                names = line.rstrip("\n").split("\t")[9:]
                cnt = {s: [0, 0, 0, 0] for s in names}
            elif not line.startswith("#"):
                for s, g in zip(names, line.rstrip("\n").split("\t")[9:]):
                    gt = g.split(":")[0].replace("|", "/")
                    k = 3 if "." in gt else 0 if gt == "0/0" else 1 if gt in ("1/1",) else 2
                    cnt[s][k] += 1
    stats = tmp_path / "stats.txt"
    stats.write_text("".join(f"PSC\t0\t{s}\t{c[0]}\t{c[1]}\t{c[2]}\t0\t0\t0\t10.0\t0\t0\t0\t{c[3]}\n"
                             for s, c in cnt.items()))
    # P2_29 misses ~70% of its genotypes: removed at the general cap 0.5, kept when old with a 0.9 cap
    def run(old_year_of_p2, extra):
        yrs = tmp_path / f"years{old_year_of_p2}.csv"
        yrs.write_text("sample,year\n" + "".join(f"{s},{old_year_of_p2 if s == 'P2_29' else 2000}\n" for s in names))
        out = tmp_path / f"qc{old_year_of_p2}"
        r = subprocess.run([sys.executable, os.path.join(BIN, "vcf_sample_qc.py"), "--vcf",
                            os.path.join(T, "raw.vcf.gz"), "--popmap", os.path.join(T, "popmap.txt"), "--stats", stats,
                            "--outgroup", "OUT", "--sample-years", yrs, "--max-sample-missing", "0.5", *extra,
                            "--outdir", out], capture_output=True, text=True)
        assert r.returncode == 0, r.stderr[-2000:]
        import csv
        return {x["sample"]: x for x in csv.DictReader(open(out / "sample_qc.tsv"), delimiter="\t")}
    assert cnt["P2_29"][3] > 0
    assert run(1900, [])["P2_29"]["status"] == "removed"                                  # no old cap
    assert run(1900, ["--max-sample-missing-old", "0.9"])["P2_29"]["status"] != "removed"  # old: looser cap
    assert run(2000, ["--max-sample-missing-old", "0.9"])["P2_29"]["status"] == "removed"  # not old: general cap
