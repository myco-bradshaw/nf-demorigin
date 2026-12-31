"""The pipeline is for any species and any user-defined populations: no names of the first study in the code or the docs,
no built-in rates or lengths of one organism, no coordinates needed, and population names that look like something else."""
import json
import os
import re
import subprocess

import pytest

from conftest import run_script

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
FIX = os.path.join(ROOT, "tests", "data", "report_fixture")


def test_nothing_of_one_study_in_code_or_docs():
    files = subprocess.run(["git", "-C", ROOT, "ls-files"], capture_output=True, text=True).stdout.split("\n")
    if len(files) < 50:
        pytest.skip("not a git checkout")
    words = re.compile(r"psilocybe|cubensis|\bantilles\b|\boceania\b|dikaryo|fruiting bod", re.I)
    allowed = re.compile(r"^(CHANGELOG\.md|tests/|assets/natural_earth/|docs/images/)")
    ok = ("two genomes per cell", '"dikaryon": "diploid"')      # the ploidy help and the metadata reader know dikaryotic fungi
    bad = []
    for f in files:
        if not f or allowed.match(f) or not f.endswith((".nf", ".py", ".sh", ".config", ".json", ".yml", ".md", ".csv", ".cff")):
            continue
        for n, line in enumerate(open(os.path.join(ROOT, f), encoding="utf-8"), 1):
            if words.search(line) and not any(x in line for x in ok):
                bad.append(f"{f}:{n}: {line.strip()[:100]}")
    assert not bad, "\n".join(bad)


def test_popmap_may_have_a_header_line(tmp_path):
    from demorigin_io import read_popmap
    (tmp_path / "pm.txt").write_text("sample\tpopulation\ns1\tA\ns2 1\n")
    assert read_popmap(tmp_path / "pm.txt") == {"s1": "A", "s2": "1"}


def test_report_without_coordinates_or_rate(tmp_path):
    """--skip_origin and no --mutation_rate: no map, no origin section, and the report says times are relative."""
    cwd = os.getcwd()
    os.chdir(FIX)
    try:
        gadma = sorted(os.path.join("gadma", f) for f in os.listdir("gadma") if f.endswith(".json"))
        run_script("make_report.py", "--summaries", *gadma, "--qc-dir", "qc", "--ci-dir", "ci", "--popmap", "popmap_qc.txt",
                   "--outdir", tmp_path)
    finally:
        os.chdir(cwd)
    page = (tmp_path / "demorigin_report.html").read_text()
    assert '<div id="map">' not in page and "<h2>Origin estimates</h2>" not in page and "GADMA fits ranked" in page
    assert "GADMA topology comparison + " not in page            # the header names only what ran
    assert "times are relative" in page


def test_number_like_names_reach_gadma_as_text():
    """YAML reads the labels: 1, No and 2020-01-01 must be quoted, ordinary names must not (their checkpoints stay valid)."""
    s = open(os.path.join(ROOT, "modules", "local", "gadma", "main.nf")).read()
    pat = re.search(r"def yaml_word = /(.*)/\n", s).group(1)
    for w in ("1", "007", "1.5", "1e5", "No", "yes", "ON", "null", "true", "2020-01-01", "0x1F", "1_000"):
        assert re.fullmatch(pat, w), w
    for w in ("PopA", "North-Sea", "NA", "9a", "St.Kilda", "Region_L1", "Norway", "n1"):
        assert not re.fullmatch(pat, w), w


def test_table_schemas_accept_number_like_names():
    for f, cols in (("schema_coords.json", ["population"]), ("schema_input.json", ["sample", "population", "library"])):
        props = json.load(open(os.path.join(ROOT, "assets", f)))["items"]["properties"]
        for c in cols:
            assert "integer" in props[c]["type"] and "string" in props[c]["type"], (f, c)
    ploidy = json.load(open(os.path.join(ROOT, "assets", "schema_input.json")))["items"]["properties"]["ploidy"]["enum"]
    assert 1 in ploidy and "haploid" in ploidy and 4 not in ploidy
