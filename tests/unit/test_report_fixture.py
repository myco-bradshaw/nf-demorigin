"""Build a whole report from tests/data/report_fixture (inputs of a real test run) and check the summary:
warnings never land among the collapsed data notes, answers come first, dates carry P(after 1492)."""
import csv
import os
import re
import sys

import numpy as np
import pytest

from conftest import run_script

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
FIX = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "data", "report_fixture"))


@pytest.fixture(scope="module")
def report(tmp_path_factory):
    out = tmp_path_factory.mktemp("report")
    cwd = os.getcwd()
    os.chdir(FIX)
    try:
        gadma = sorted(os.path.join("gadma", f) for f in os.listdir("gadma") if f.endswith(".json"))
        run_script("make_report.py", "--summaries", *gadma, "--psi-prefix", "psi", "--div-prefix", "diversity",
                   "--qc-dir", "qc", "--ci-dir", "ci", "--popmap", "popmap_qc.txt", "--coords", "coords.csv",
                   "--mutation-rate", "0.0000001", "--mutation-rate-range", "0.00000005,0.0000002",
                   "--generation-time-range", "0.5,2", "--threshold-year", "1492", "--outdir", out)
    finally:
        os.chdir(cwd)
    rows = list(csv.DictReader(open(out / "summary_verdicts.tsv"), delimiter="\t"))
    return out, rows


def test_sections_in_order(report):
    _, rows = report
    order = ["Answers", "Caveats that change interpretation", "Data notes"]
    seen = [order.index(r["section"]) for r in rows]
    assert seen == sorted(seen) and set(seen) >= {0, 1, 2}


def test_no_warning_hidden_in_notes(report):
    _, rows = report
    bad = [r["finding"] for r in rows if r["section"] == "Data notes"
           and re.search(r"WARNING|not converge|poorly|INCONSISTENT|DISAGREE|does NOT|lopsided|bias|removed by", r["finding"])]
    assert not bad, bad


def test_unconverged_set_not_interpreted(report):
    # the fixture's fits did not converge (1 of 2 repeats at the best logL; Godambe: not at an optimum), so
    # the set gets one NOT INTERPRETED caveat and no topology, founder or dating answers
    out, rows = report
    ans = [r for r in rows if r["section"] == "Answers"]
    assert not [r for r in ans if "best fit is topology" in r["finding"]]
    assert not [r for r in ans if "years before sampling" in r["finding"]]
    cav = [r["finding"] for r in rows if r["section"] == "Caveats that change interpretation"]
    assert any(c.startswith("P0-P1-P2: NOT INTERPRETED") and "repeats" in c for c in cav)
    rank = list(csv.DictReader(open(out / "topology_ranking.tsv"), delimiter="\t"))
    assert all(r["status"].startswith("NOT INTERPRETED") and r["repeats_agree"] == "NO" for r in rank)
    assert all(r["claic"] == "" for r in rank)                      # CLAIC of an unconverged fit is not shown
    tests = list(csv.DictReader(open(out / "model_tests.tsv"), delimiter="\t"))
    assert tests and all(t["support_for_best"].startswith("unresolved") for t in tests)
    tl = list(csv.DictReader(open(out / "split_timeline.tsv"), delimiter="\t"))
    assert tl and all(r["interpreted"].startswith("no") for r in tl)   # raw dates kept, marked
    order = (out / "trio_time_order.tsv").read_text()
    assert "not checked" in order                                   # an empty check says why


@pytest.mark.parametrize("clock", [False, True])
def test_converged_set_interpreted(tmp_path, clock):
    # the same fixture with the convergence requirements met: the set's answers come back, dated with P(after);
    # with a temporal-signal clock (and the default rate), the dates use the rate per year
    import json
    import shutil
    fix = tmp_path / "fix"
    shutil.copytree(FIX, fix)
    for f in (fix / "gadma").glob("*.json"):
        d = json.load(open(f))
        rc = d.get("repeat_convergence") or {}
        if rc:
            rc["n_at_best"] = rc["n_repeats"]
        json.dump(d, open(f, "w"))
    for f in list((fix / "ci").rglob("*.json")):
        d = json.load(open(f))
        if "convergence" in d:
            d["convergence"]["converged"] = True
        json.dump(d, open(f, "w"))
    extra = []
    if clock:
        ts = {"n_specimens": 12, "oldest_year": 1904, "newest_year": 2024, "year_span": 120, "slope_per_year": 1e-5,
              "slope_ci95": [5e-6, 2e-5], "p_date_randomisation": 0.001, "p_date_randomisation_within_populations": 0.01,
              "rate_per_site_per_year": 1e-7, "rate_ci95": [5e-8, 2e-7], "rate_upper_bound": 2e-7,
              "rate_bootstrap_draws": list(np.linspace(5e-8, 2e-7, 100)), "usable": True, "verdict": "a clock"}
        (fix / "ts.json").write_text(json.dumps(ts))
        extra = ["--temporal-signal", "ts.json", "--mutation-rate-source", "default"]
    cwd = os.getcwd()
    os.chdir(fix)
    try:
        gadma = sorted(os.path.join("gadma", f) for f in os.listdir("gadma") if f.endswith(".json"))
        run_script("make_report.py", "--summaries", *gadma, "--psi-prefix", "psi", "--div-prefix", "diversity",
                   "--qc-dir", "qc", "--ci-dir", "ci", "--popmap", "popmap_qc.txt", "--coords", "coords.csv",
                   "--mutation-rate", "0.0000001", "--mutation-rate-range", "0.00000005,0.0000002",
                   "--generation-time-range", "0.5,2", "--threshold-year", "1492", "--min-repeats-agree", "2",
                   "--outdir", tmp_path / "out", *extra)
    finally:
        os.chdir(cwd)
    rows = list(csv.DictReader(open(tmp_path / "out" / "summary_verdicts.tsv"), delimiter="\t"))
    ans = [r for r in rows if r["section"] == "Answers"]
    assert [r for r in ans if "best fit is topology" in r["finding"]]
    dated = [r for r in ans if "years before sampling" in r["finding"]]
    assert dated and all("P(after 1492)" in r["finding"] for r in dated)
    assert not any("NOT INTERPRETED" in r["finding"] for r in rows)
    tl = list(csv.DictReader(open(tmp_path / "out" / "split_timeline.tsv"), delimiter="\t"))
    if clock:
        assert any("Temporal signal (12 dated specimens" in r["finding"] for r in rows)
        assert any("No --mutation_rate was given" in r["finding"] for r in rows)
        assert all("rate per year" not in r["finding"] or "per site per year" in r["finding"] for r in dated)
        assert {r["dating_rate"] for r in tl if r.get("dating_rate")} == {"temporal signal"}
        assert (tmp_path / "out" / "temporal_signal.tsv").exists()
    else:
        assert {r["dating_rate"] for r in tl if r.get("dating_rate")} == {"mutation rate range"}


def test_sampling_year_from_collection_years(report):
    _, rows = report
    assert any("median collection year" in r["finding"] for r in rows)


def test_html_has_grouped_summary(report):
    out, _ = report
    page = (out / "demorigin_report.html").read_text()
    assert page.index("<b>Answers</b>") < page.index("Caveats that change interpretation") < page.index("Data notes")


def test_maps_need_no_internet(tmp_path):
    # cartopy fetched Natural Earth files while saving the first map, so on a compute node without internet
    # the REPORT step failed inside savefig. The bundled files must be enough, and without them the map
    # must fall back to plain axes instead of failing. Fresh processes: cartopy caches geometries.
    pytest.importorskip("cartopy")
    env = dict(os.environ, HOME=str(tmp_path), MPLBACKEND="Agg", PYTHONPATH=os.path.join(ROOT, "bin"))
    for v in ("https_proxy", "HTTPS_PROXY", "http_proxy", "HTTP_PROXY"):
        env[v] = "http://127.0.0.1:9"                         # every download is refused
    code = """
import sys, cartopy, make_report as mr
cartopy.config["data_dir"] = sys.argv[2]
mr.MAP_DATA = sys.argv[1] or None
for c in ({"Asia": (15, 105), "Oceania": (-18, 178), "USA": (30, -90)}, {"Antilles": (18, -70), "PR": (18.2, -66.5)}):
    mr.set_plot_frame([x[1] for x in c.values()])
    fig, ax, proj = mr.map_axes(c)
    fig.savefig(sys.argv[2] + ".png")
    print(proj is not None)
"""
    import subprocess
    for data, want in ((os.path.join(ROOT, "assets", "natural_earth"), "True"), ("", "False")):
        p = subprocess.run([sys.executable, "-c", code, data, str(tmp_path / ("cache" + want))], env=env,
                           capture_output=True, text=True, timeout=300)
        assert p.returncode == 0, p.stderr
        assert p.stdout.split() == [want, want], p.stdout + p.stderr


def test_tree_check_in_the_report(tmp_path):
    """The tree check is a table and a page section, and is stated for a set whose GADMA fits are not interpreted."""
    import json
    tree = tmp_path / "tree"
    tree.mkdir()
    (tree / "P0-P1-P2.tree_check.json").write_text(json.dumps({
        "set_id": "P0-P1-P2", "status": "clear", "first": "P0", "closest_pair": ["P1", "P2"], "support": 1.0,
        "n_bootstrap": 100, "f4_first": 0.001, "f4_first_z": 0.4, "fst_closest": 0.02, "barely_distinct": True}))
    (tree / "P0-P1-P2.tree_check.tsv").write_text(
        "set_id\tpair\tsplits_first_if_closest\tdifference\tfst\tstatus\nP0-P1-P2\tP1|P2\tP0\t0.2\t0.02\tclear\n")
    cwd = os.getcwd()
    os.chdir(FIX)
    try:
        gadma = sorted(os.path.join("gadma", f) for f in os.listdir("gadma") if f.endswith(".json"))
        run_script("make_report.py", "--summaries", *gadma, "--popmap", "popmap_qc.txt", "--coords", "coords.csv",
                   "--tree-dir", tree, "--outdir", tmp_path / "out")
    finally:
        os.chdir(cwd)
    rows = list(csv.DictReader(open(tmp_path / "out" / "summary_verdicts.tsv"), delimiter="\t"))
    hit = [r for r in rows if "tree check" in r["finding"]]
    assert [r["section"] for r in hit] == ["Answers"] and "P0 splits off first" in hit[0]["finding"]
    assert [r["section"] for r in rows if "barely distinct" in r["finding"]] == ["Data notes"]
    assert "Which tree do the data support?" in open(tmp_path / "out" / "demorigin_report.html").read()
    assert len(list(csv.DictReader(open(tmp_path / "out" / "tree_check.tsv"), delimiter="\t"))) == 1
