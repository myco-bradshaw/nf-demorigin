"""Audit of the GADMA steps: which model is reported, merged repeat batches, the checkpoint loop, the launcher's
storage and resume patches, and the ranking when CLAIC cannot be used."""
import json
import os
import subprocess
import sys
import time

import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
BIN = os.path.join(ROOT, "bin")
sys.path.insert(0, BIN)

import make_report as mr  # noqa: E402
import summarize_gadma as sg  # noqa: E402

BOUNDS = "INFO: Some parameters of the best model hit their bounds: m1_21 hit lower bounds"


def table(heading, col, rows):
    """A GADMA.log table as GADMA 2.0.3 prints it; rows: (run, logL, score or None)."""
    out = [heading, f"Number\tlog-likelihood\t{col}\tModel\tUnits"]
    for run, ll, sc in rows:
        cell = "None" if sc is None else f"{sc:.2f} (eps=1.0e-05)" if col.startswith("CLAIC") else f"{sc:.2f}"
        out.append(f"Run {run}\t{ll:.2f}\t{cell}\t [Nanc = 38913] [ m ]\tm\t(theta =  1.0)\tphysical, time in generations")
    return "\n".join(out) + "\n"


def gadma_dir(d, ll_rows, claic_rows, bounds_ll=False, bounds_claic=False, tag="", repeats=True):
    d.mkdir(parents=True)
    if repeats:
        for r in {r[0] for r in ll_rows}:
            (d / str(r)).mkdir()
    (d / "GADMA.log").write_text(
        "[000:01:00]\n" + table(sg.HEADING_OF["best_logLL_model"], "CLAIC score", ll_rows)
        + (f"\n{BOUNDS}\n" if bounds_ll else "") + "\nYou can find the Python code\n\n"
        + table(sg.HEADING_OF["best_claic_model"], "CLAIC score", claic_rows)
        + (f"\n{BOUNDS}\n" if bounds_claic else "") + "\n--Finish pipeline--\n")
    for stem in ("best_logLL_model", "best_claic_model"):
        (d / f"{stem}_demes_code.py.yml").write_text(f"{stem} {tag}\n")
        (d / f"{stem}_moments_code.py").write_text(f"# {stem} {tag}\n")
    (d / "runtime.tsv").write_text("100\t0\t0\n")
    return d


# ---- which model is reported -------------------------------------------------------------------------------
def test_claic_printed_with_its_step_size_is_read(tmp_path):
    d = gadma_dir(tmp_path / "g", [(7, -11455.36, None)], [(10, -11960.32, 30930.55), (1, -13495.87, None)])
    o = sg.parse_log(str(d))
    assert o["score_kind"] == "CLAIC" and o["claic_model_score"] == 30930.55 and o["claic_model_loglik"] == -11960.32


def test_lowest_claic_of_a_repeat_short_of_the_optimum_is_not_reported(tmp_path):
    # the pilot's numbers: a CLAIC penalty of thousands of units, repeats hundreds of log units apart
    d = gadma_dir(tmp_path / "g", [(7, -11455.36, 31000.0), (3, -11456.0, 31050.0), (10, -11960.32, 30930.55)],
                  [(10, -11960.32, 30930.55), (7, -11455.36, 31000.0), (3, -11456.0, 31050.0)])
    y, stem, why = sg.choose_model(str(d), "aic")
    assert stem == "best_logLL_model" and "505.0 below" in why
    assert sg.find_best_yaml(str(d), "aic") == y == sg.find_best_yaml(str(d), "logLL")


def test_best_claic_among_the_repeats_at_the_optimum_is_reported(tmp_path):
    d = gadma_dir(tmp_path / "g", [(7, -11455.36, 23100.0), (3, -11456.0, 23050.0)],
                  [(3, -11456.0, 23050.0), (7, -11455.36, 23100.0)])
    assert sg.choose_model(str(d), "aic")[1:] == ("best_claic_model", "best CLAIC")
    assert sg.choose_model(str(d), "logLL")[1] == "best_logLL_model"


# ---- repeat batches ------------------------------------------------------------------------------------------
def batches(*args):
    return subprocess.run([sys.executable, os.path.join(BIN, "gadma_batches.py"), *map(str, args)],
                          capture_output=True, text=True, check=True)


def test_merge_takes_each_criterions_files_from_the_batch_that_wins_it(tmp_path):
    main = gadma_dir(tmp_path / "fit", [(1, -1000.0, 2100.0), (2, -1050.0, None)], [(1, -1000.0, 2100.0), (2, -1050.0, None)],
                     bounds_claic=True, tag="main")
    batch = gadma_dir(tmp_path / "fit_b2", [(1, -990.0, 2150.0), (2, -1020.0, 2300.0)],
                      [(1, -990.0, 2150.0), (2, -1020.0, 2300.0)], tag="batch")
    batches("merge", main, batch)
    assert (main / "best_logLL_model_demes_code.py.yml").read_text() == "best_logLL_model batch\n"
    assert (main / "best_claic_model_demes_code.py.yml").read_text() == "best_claic_model main\n"
    assert (main / "best_claic_model_moments_code.py").read_text() == "# best_claic_model main\n"
    txt = (main / "GADMA.log").read_text()
    o = sg.parse_log(str(main))
    assert o["claic_model_loglik"] == -1000.0 and o["claic_model_score"] == 2100.0 and o["logLL_model_loglik"] == -990.0
    assert [r["run"] for r in o["repeats"]] == ["3", "1", "4", "2"]
    # the bounds note stays with the model it was printed for
    assert sg.bounds_note(txt, sg.HEADING_OF["best_claic_model"]) == BOUNDS
    assert sg.bounds_note(txt, sg.HEADING_OF["best_logLL_model"]) is None


def test_no_result_table_ends_the_batch_loop(tmp_path):
    d = tmp_path / "g"
    d.mkdir()
    (d / "GADMA.log").write_text("nothing to read\n")
    r = batches("agree", d, "--min-agree", 3)
    k, _, need = map(int, r.stdout.split())
    assert k >= need and "not checked" in r.stderr


# ---- checkpoint loop -----------------------------------------------------------------------------------------
FAKE = """#!/usr/bin/env bash
[ "$1" = "--patch-id" ] && { echo patch1; exit 0; }
out=$(sed -n 's/^Output directory: //p' "$2")
mkdir -p "$out/1"; echo x > "$out/params_file"; echo s > "$out/1/save_file"
sleep %s
"""


def wrapper(tmp_path, runtime):
    b = tmp_path / "fakebin"
    b.mkdir()
    for name, text in (("gadma", "#!/usr/bin/env bash\necho 'GADMA 2.0.3'\n"), ("gadma_patched.py", FAKE % runtime)):
        (b / name).write_text(text)
        (b / name).chmod(0o755)
    (tmp_path / "fit.params").write_text("Output directory: fit_gadma\nNumber of repeats: 2\n")
    (tmp_path / "fit.fs").write_text("3 3 unfolded\n")
    return ["bash", os.path.join(BIN, "gadma_checkpointed.sh"), "fit.params", "fit_gadma", str(tmp_path / "ck"), "60",
            "true", "fit.fs"], dict(os.environ, PATH=f"{b}:{os.environ['PATH']}")


def test_a_finished_fit_does_not_wait_for_the_next_checkpoint(tmp_path):
    cmd, env = wrapper(tmp_path, 1)
    t = time.time()
    r = subprocess.run(cmd, cwd=tmp_path, env=env, capture_output=True, text=True)   # until its output pipe closes
    assert r.returncode == 0, r.stderr
    assert time.time() - t < 20          # it used to take the rest of the 60 s interval
    assert (tmp_path / "ck" / "finished" / "1" / "save_file").exists()


def test_a_stopped_fit_saves_and_ends_at_once(tmp_path):
    cmd, env = wrapper(tmp_path, 45)
    t = time.time()
    p = subprocess.Popen(cmd, cwd=tmp_path, env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    while not (tmp_path / "fit_gadma" / "1" / "save_file").exists() and time.time() - t < 20:
        time.sleep(0.1)
    time.sleep(0.5)
    p.terminate()
    assert p.wait(timeout=20) == 143
    assert (tmp_path / "ck" / "gadma" / "1" / "save_file").exists() and (tmp_path / "ck" / "fingerprint").exists()


# ---- the launcher's storage and resume patches (need GADMA) ------------------------------------------------
def test_shared_table_holds_only_the_stored_models_entries():
    pytest.importorskip("gadma")
    code = """
import warnings; warnings.filterwarnings("ignore")
import gadma_patched; gadma_patched.apply()
from gadma.engines import get_engine
from gadma.models import StructureDemographicModel as M
from gadma.core.shared_dict import SharedDictForCoreRun
e = get_engine("moments")
e.set_model(M([1, 1], [2, 1], has_migs=True, has_sels=False, has_dom=False, has_dyns=True, sym_migs=False,
              frac_split=False, has_p_misid=False))
xs = [[v.resample() for v in e.model.variables] for _ in range(50)]
for x in xs:
    e.saved_add_info[e._get_key(x, 0.01)] = {"theta": 1.0, "failed_f": 0.0}
d = SharedDictForCoreRun()
for i in range(3):
    d.update_best_model_for_process(i, "log-likelihood", e, xs[i], {"log-likelihood": -100.0 - i})
d.update_best_model_for_process(1, "log-likelihood", e, xs[7], {"log-likelihood": -50.0})     # better: kept
d.update_best_model_for_process(2, "log-likelihood", e, xs[8], {"log-likelihood": -500.0})    # worse: not
rows = d.get_models_in_group("log-likelihood")
got = {i: (y["log-likelihood"], len(en.saved_add_info), e._get_key(x, 0.01) in en.saved_add_info) for i, (en, x, y) in rows}
assert got == {0: (-100.0, 1, True), 1: (-50.0, 1, True), 2: (-102.0, 1, True)}, got
assert len(e.saved_add_info) == 50      # the repeat's own engine keeps its cache
print("ok")
"""
    r = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, env=dict(os.environ, PYTHONPATH=BIN))
    assert r.stdout.strip().endswith("ok"), r.stderr[-2000:]


def test_a_restored_stage_is_registered_once():
    pytest.importorskip("gadma")
    code = """
import warnings; warnings.filterwarnings("ignore")
from types import SimpleNamespace as NS
from gadma.core.core_run import CoreRun
CoreRun.intermediate_callback = lambda self, x, y: self.seen.append("end of stage")
import gadma_patched; gadma_patched.patch_resume()
def run(result, x_best, y_best, claic=False):
    seen = []
    r = NS(seen=seen, x_best=x_best, y_best=y_best, claic_score=claic, base_callback=lambda x, y: seen.append(y))
    CoreRun.intermediate_callback(r, [1], result)
    return seen
assert run(-300.5, None, None) == [-300.5, "end of stage"]          # restored: registered first
assert run(-300.5, [1], -300.5) == ["end of stage"]                 # fitted in this process: already registered
assert run(-334.2, [1], -300.5) == ["end of stage"]                 # a later, worse stage
assert run(-300.5, None, None, claic=True) == [-300.5]              # linked SNPs: GADMA's CLAIC is skipped
print("ok")
"""
    r = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, env=dict(os.environ, PYTHONPATH=BIN))
    assert r.stdout.strip().endswith("ok"), r.stderr[-2000:]


# ---- ranking and the pilot's advice --------------------------------------------------------------------------
def fit(order, model, ll, claic_score=None):
    return {"set_id": "A-B-C", "run_id": f"A-B-C__{order}__{model}", "order_id": order, "model_id": model,
            "final_structure": model, "population_order": order.split("-"), "ancestral_lineage": order[0],
            "loglik_recomputed": ll, "model_loglik": ll, "logLL_model_loglik": ll, "claic_model_score": claic_score,
            "repeat_convergence": {"n_repeats": 10, "n_at_best": 4, "best_loglik": ll}}


def ci(k, converged=False):
    return {"n_parameters": k, "dropped": [], "claic": 1.0, "claic_valid": converged,
            "convergence": {"converged": converged}}


def test_ranking_without_a_valid_claic_uses_the_likelihood_not_gadmas_claic():
    # GADMA's CLAIC would put the worse fit first; one structure, so the log-likelihood compares them
    runs = [fit("A-B-C", "2,1,1", -1000.0, 2500.0), fit("B-A-C", "2,1,1", -900.0, 2900.0)]
    rows, best = mr.rank_topologies(runs, {r["run_id"]: ci(12) for r in runs})
    assert rows[0]["criterion"].startswith("logL") and best["A-B-C"]["order_id"] == "B-A-C"


def test_ranking_several_structures_without_a_valid_claic_counts_parameters():
    # used to be 'none available', which left the first fit on top whatever its likelihood
    runs = [fit("A-B-C", "1,1,1", -1000.0, 2500.0), fit("B-A-C", "2,1,1", -900.0, 2900.0), fit("B-A-C", "1,1,1", -901.0, 2901.0)]
    cis = {runs[0]["run_id"]: ci(8), runs[1]["run_id"]: ci(12), runs[2]["run_id"]: ci(8, True)}
    rows, best = mr.rank_topologies(runs, cis)
    assert [r["run_id"] for r in rows] == [runs[2]["run_id"], runs[1]["run_id"], runs[0]["run_id"]]
    assert rows[0]["criterion"].startswith("AIC from logL") and rows[1]["delta_score"] == pytest.approx(6.0)
    assert mr.crit_short(rows[0]["criterion"]) == "AIC"


def pilot(gap, at_best=3, n=10):
    return {"set_id": "s", "order_id": "o", "run_id": "s__o", "gadma_runtime_seconds": 3600, "gadma_cpus": n,
            "repeat_convergence": {"n_repeats": n, "n_at_best": at_best, "tolerance_logL": 1.0, "gap_to_second": 0.5,
                                   "best_loglik": -10.0},
            "repeat_traces": [{"repeat": 1, "fraction_of_time_to_best": 0.4, "longest_productive_gap": gap}]}


def test_pilot_advice_follows_the_runs_own_stopping_rule():
    def notes(gap):
        return " ".join(mr.pilot_summary([pilot(gap)], {}, 3, 0, stuck=200)[1])
    assert "--gadma_stuck_generations 150 (now 200)" in notes(120)       # was: keep GADMA's default (100)
    assert "keep --gadma_stuck_generations 200, or raise it to 238" in notes(190)


def test_pilot_judges_agreement_as_the_run_does(monkeypatch):
    monkeypatch.setattr(mr, "MIN_REPEATS_AGREE", 3)
    assert "3 of 24 repeats reach" in " ".join(mr.pilot_summary([pilot(10, 3, 24)], {}, 3, 0)[1])
    two = " ".join(mr.pilot_summary([pilot(10, 2, 5)], {}, 3, 0)[1])
    assert "only 2 of 5" in two and "need 3" in two


# ---- collection years ----------------------------------------------------------------------------------------
def test_temporal_signal_reads_years_like_every_other_step(tmp_path):
    import demorigin_io
    import temporal_signal
    p = tmp_path / "years.csv"
    p.write_text("sample,population,latitude,longitude,year\nA,X,19.5,-96.9,1956\nB,X,35.7,139.7,2004\nC,X,1,2,N/A\n")
    assert temporal_signal.read_years is demorigin_io.read_years
    assert temporal_signal.read_years(str(p)) == {"A": 1956, "B": 2004, "C": None}


def test_summary_names_the_reported_model(tmp_path):
    pytest.importorskip("demes")
    import demes
    b = demes.Builder(time_units="generations")
    b.add_deme("anc", epochs=[{"start_size": 100, "end_time": 50}])
    b.add_deme("A", ancestors=["anc"], epochs=[{"start_size": 100}])
    b.add_deme("B", ancestors=["anc"], epochs=[{"start_size": 100}])
    d = gadma_dir(tmp_path / "g", [(7, -1000.0, 3000.0), (3, -1200.0, 2900.0)],
                  [(3, -1200.0, 2900.0), (7, -1000.0, 3000.0)], bounds_claic=True)
    demes.dump(b.resolve(), d / "best_logLL_model_demes_code.py.yml")
    (tmp_path / "s.json").write_text(json.dumps({"folded": True, "pops": ["A", "B"], "projections": [4, 4]}))
    r = subprocess.run([sys.executable, os.path.join(BIN, "summarize_gadma.py"), "--gadma-dir", str(d), "--sfs-json",
                        str(tmp_path / "s.json"), "--fs", str(tmp_path / "none.fs"), "--set-id", "A-B", "--order-id", "A-B",
                        "--out", str(tmp_path / "o")], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-2000:]
    o = json.loads((tmp_path / "o.json").read_text())
    assert o["model_loglik"] == -1000.0 and "stopped 200.0 below" in o["model_chosen_by"]
    assert o["hit_bounds"] is False       # the note belonged to the CLAIC model, which is not the one reported
