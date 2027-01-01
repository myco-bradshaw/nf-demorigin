"""Mixed samples leave before relatives are looked for; an origin point that is no location is not reported as an answer."""
import csv
import json
import os
import re
import shutil
import subprocess
import sys

import numpy as np
import pytest

from conftest import run_script

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
BIN = os.path.join(ROOT, "bin")
FIX = os.path.join(ROOT, "tests", "data", "report_fixture")


def _cohort(tmp, n_sites=6000, n_samples=8, seed=5):
    """S0..S7 unrelated; MIX holds the DNA of S0 and S1, has the most data and reads split unevenly between the two."""
    rng = np.random.default_rng(seed)
    p = rng.uniform(0.15, 0.85, n_sites)
    G = (rng.random((n_samples, n_sites)) < p).astype(int) + (rng.random((n_samples, n_sites)) < p).astype(int)
    names = [f"S{i}" for i in range(n_samples)] + ["MIX"]
    lines = ["##fileformat=VCFv4.2", '##FORMAT=<ID=GT,Number=1,Type=String,Description="g">',
             '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="a">', "##contig=<ID=c1,length=9000000>",
             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(names)]
    stats = {s: [0, 0, 0, 0] for s in names}              # hom ref, hom alt, het, missing
    for j in range(n_sites):
        cells = []
        for i, s in enumerate(names):
            share = (0.75 * G[0, j] + 0.25 * G[1, j]) / 2 if s == "MIX" else G[i, j] / 2
            alt = int(rng.binomial(40, share)) if 0 < share < 1 else int(40 * share)
            g = 1 if 0 < share < 1 else int(2 * share)
            if s != "MIX" and rng.random() < 0.05:
                cells.append("./.:0,0")
                stats[s][3] += 1
                continue
            cells.append(("0/0", "0/1", "1/1")[g] + f":{40 - alt},{alt}")
            stats[s][(0, 2, 1)[g]] += 1
        lines.append(f"c1\t{100 + j * 1000}\t.\tA\tC\t50\tPASS\t.\tGT:AD\t" + "\t".join(cells))
    (tmp / "g.vcf").write_text("\n".join(lines) + "\n")
    (tmp / "pm.txt").write_text("".join(f"{s}\tP1\n" for s in names))
    (tmp / "st.txt").write_text("".join(
        f"PSC\t0\t{s}\t{rr}\t{aa}\t{het}\t0\t0\t0\t40.0\t0\t0\t0\t{mis}\n" for s, (rr, aa, het, mis) in stats.items()))


def _qc(tmp, out, *extra):
    run_script("vcf_sample_qc.py", "--vcf", tmp / "g.vcf", "--popmap", tmp / "pm.txt", "--stats", tmp / "st.txt",
               "--outdir", tmp / out, "--clone-correct", "--remove-relatives", *extra)
    return {r["sample"]: r for r in csv.DictReader(open(tmp / out / "sample_qc.tsv"), delimiter="\t")}


def test_a_mixed_sample_does_not_take_its_parts_with_it(tmp_path):
    _cohort(tmp_path)
    run_script("genotype_qc.py", "--vcf", tmp_path / "g.vcf", "--popmap", tmp_path / "pm.txt", "--max-sample-missing", "0.5",
               "--permutations", "9", "--out", tmp_path / "mix")
    assert json.load(open(tmp_path / "mix_summary.json"))["mixed_samples"] == ["MIX"]
    # not known to be mixed: samples "related" to it go, and it stays, because it has the most data
    old = _qc(tmp_path, "old")
    assert old["MIX"]["status"] == "keep"
    assert {s for s, r in old.items() if r["status"] == "removed"} >= {"S0", "S1"}
    # excluded first: both parts stay, and nothing else changes
    new = _qc(tmp_path, "new", "--mixture", tmp_path / "mix_summary.json", "--exclude-mixed")
    assert {s for s, r in new.items() if r["status"] == "removed"} == {"MIX"}
    assert new["MIX"]["reason"].startswith("mixed") and not new["S0"]["related_group"]
    assert "MIX" not in (tmp_path / "new" / "keep_samples.txt").read_text()
    assert json.load(open(tmp_path / "new" / "qc_summary.json"))["removed_mixed"] == 1
    # only reported: it stays in the data set, and so does everyone else
    rep = _qc(tmp_path, "rep", "--mixture", tmp_path / "mix_summary.json")
    assert {r["status"] for r in rep.values()} == {"keep"} and not any(r["related_group"] for r in rep.values())
    notes = json.load(open(tmp_path / "rep" / "qc_summary.json"))["warnings"]
    assert any(n.startswith("MIX: flagged as mixed") for n in notes)


def test_samples_without_enough_data_are_not_in_the_mixture_cohort(tmp_path):
    _cohort(tmp_path)
    txt = (tmp_path / "g.vcf").read_text().split("\n")
    for k, line in enumerate(txt):                        # MIX loses 80% of its genotypes
        if line.startswith("c1") and k % 5:
            txt[k] = re.sub(r"\t[^\t]+$", "\t./.:0,0", line)
    (tmp_path / "g.vcf").write_text("\n".join(txt))
    for cap, flagged in (("0.5", []), ("0.9", ["MIX"])):
        run_script("genotype_qc.py", "--vcf", tmp_path / "g.vcf", "--popmap", tmp_path / "pm.txt", "--max-sample-missing", cap,
                   "--permutations", "9", "--out", tmp_path / "m")
        assert json.load(open(tmp_path / "m_summary.json"))["mixed_samples"] == flagged


def _report(tmp, psi_edge, div_edge, uncertainty):
    d = tmp / "in"
    shutil.copytree(FIX, d)
    psi, div = json.load(open(d / "psi_summary.json")), json.load(open(d / "diversity_summary.json"))
    psi["origin"]["on_grid_edge"], div["origin"]["on_grid_edge"] = psi_edge, div_edge
    div["origin_uncertainty"] = uncertainty
    json.dump(psi, open(d / "psi_summary.json", "w"))
    json.dump(div, open(d / "diversity_summary.json", "w"))
    subprocess.run([sys.executable, os.path.join(BIN, "make_report.py"), "--psi-prefix", "psi", "--div-prefix", "diversity",
                    "--qc-dir", "qc", "--popmap", "popmap_qc.txt", "--coords", "coords.csv", "--outdir", str(tmp / "out")],
                   cwd=d, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    text = (tmp / "out" / "summary_verdicts.txt").read_text()
    answers, rest = text.split("## Caveats")
    rows = {r["evidence"]: r for r in csv.DictReader(open(tmp / "out" / "origin_estimates.tsv"), delimiter="\t")}
    html = (tmp / "out" / "demorigin_report.html").read_text()
    return answers, rest, rows, html


GOOD = {"permutation_p": 0.01, "permutations": 719, "permutation_exhaustive": True, "permutation_min_p": 0.0014,
        "bootstrap_replicates": 100, "bootstrap_distance_km_95": 200.0, "bootstrap_support_nearest": 1.0, "leave_one_out": []}


@pytest.mark.parametrize("psi_edge,div_edge,p", [(True, True, 0.4), (True, False, 0.4), (False, False, 0.01), (False, True, 0.01)])
def test_only_a_supported_location_is_an_answer(tmp_path, psi_edge, div_edge, p):
    answers, rest, rows, html = _report(tmp_path, psi_edge, div_edge, dict(GOOD, permutation_p=p))
    cline_ok = not div_edge and p <= 0.05
    assert "orders them from nearest to farthest" in answers                     # the direction stays an answer
    assert ("places the origin of spread at" in answers) == (not psi_edge)
    assert ("does not place the origin: its best point" in rest) == psi_edge
    assert ("Diversity declines with distance" in answers) == cline_ok
    assert ("The diversity cline does not place the origin" in rest) == (not cline_ok)
    assert ("km apart" in answers) == (not psi_edge and cline_ok)
    assert (rows["ψ / TDOA"]["nearest_population"] == "none (not a location)") == psi_edge
    assert (rows["diversity cline"]["nearest_population"] == "none (not a location)") == (not cline_ok)
    marks = json.loads(re.search(r"(\{\"pops\".*?\});?\n", html).group(1))
    assert (marks["psi_origin"] is None) == psi_edge and (marks["div_origin"] is None) == (not cline_ok)
    assert "ψ/TDOA" in html
