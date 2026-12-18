"""Build a whole report from tests/data/report_fixture (inputs of a real test run) and check the summary:
warnings never land among the collapsed data notes, answers come first, dates carry P(after 1492)."""
import csv
import os
import re
import sys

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


def test_key_answers_present_and_flagged(report):
    _, rows = report
    ans = [r for r in rows if r["section"] == "Answers"]
    topo = [r for r in ans if "best fit is topology" in r["finding"]]
    assert topo and topo[0]["answer_has_caveat"] == "yes"          # unconverged test fit: shown with ⚠
    dated = [r for r in ans if "years before sampling" in r["finding"]]
    assert dated and all("P(after 1492)" in r["finding"] for r in dated)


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
