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
    (tmp_path / "pm.txt").write_text("sample\tpopulation\ns1\tA\ns2 B\n")
    assert read_popmap(tmp_path / "pm.txt") == {"s1": "A", "s2": "B"}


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


def test_words_reach_gadma_as_text():
    """YAML reads the labels: No, on and null must be quoted, other names must not (their checkpoints stay valid)."""
    s = open(os.path.join(ROOT, "modules", "local", "gadma", "main.nf")).read()
    pat = re.search(r"def yaml_word = /(.*)/\n", s).group(1)
    for w in ("No", "yes", "ON", "null", "true", "n"):
        assert re.fullmatch(pat, w), w
    for w in ("PopA", "NA", "Region_L1", "Norway", "n1"):
        assert not re.fullmatch(pat, w), w


def test_population_names_the_models_can_hold():
    """demes, the format of GADMA's models, takes Python identifiers only: every entrance applies the same rule."""
    import sys
    sys.path.insert(0, os.path.join(ROOT, "scripts"))
    import make_samplesheet as ms
    rules = [json.load(open(os.path.join(ROOT, "assets", f)))["items"]["properties"]["population"]["pattern"]
             for f in ("schema_coords.json", "schema_input.json")] + [ms.POP_OK.pattern]
    assert len(set(rules)) == 1 and "/[A-Za-z][A-Za-z0-9_]*/" in open(os.path.join(ROOT, "workflows", "demorigin.nf")).read()
    for n in ("PopA", "NA", "No", "North_Sea", "Antilles_L2"):
        assert re.match(rules[0], n) and n.isidentifier() and ms.clean_pop(n) == n
    for n, want in (("1", "pop1"), ("North-Sea", "North_Sea"), ("St. Kilda", "St_Kilda"), ("9a", "pop9a")):
        assert not re.match(rules[0], n) and ms.clean_pop(n) == want


def test_samples_may_be_numbers():
    props = json.load(open(os.path.join(ROOT, "assets", "schema_input.json")))["items"]["properties"]
    for c in ("sample", "library"):
        assert "integer" in props[c]["type"] and "string" in props[c]["type"], c
    assert 1 in props["ploidy"]["enum"] and "haploid" in props["ploidy"]["enum"] and 4 not in props["ploidy"]["enum"]


def haploid_vcf(path, names, coding):
    import numpy as np
    rng = np.random.default_rng(4)
    with open(path, "w") as fh:
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(names) + "\n")
        for i in range(3000):
            a = (rng.random(len(names)) < rng.uniform(.1, .9)).astype(int)
            fh.write(f"c1\t{1 + 5000 * i}\t.\tA\t{'C' if i % 3 else 'G'}\t.\t.\t.\tGT\t" + "\t".join(coding.format(x) for x in a) + "\n")


@pytest.mark.parametrize("coding", ["{0}", "{0}/{0}"])
def test_haploid_organisms_called_as_diploid(tmp_path, coding):
    """One genome copy per specimen in both new steps, whether the caller wrote 1 or 1/1."""
    names = [f"{p}{i}" for p in "ABC" for i in range(5)]
    haploid_vcf(tmp_path / "in.vcf", names, coding)
    (tmp_path / "pm.txt").write_text("".join(f"{n} {n[0]}\n" for n in names))
    for ploidy in ("haploid", "auto"):
        run_script("haplotype_checks.py", "--vcf", tmp_path / "in.vcf", "--popmap", tmp_path / "pm.txt", "--ploidy", ploidy, "--out", tmp_path / "h")
        r = json.load(open(tmp_path / "h_checks.json"))
        assert r["flagged"] == {} and r["populations"] == {} and "no diploid specimens" in r["findings"][0][1]
    run_script("diyabc_prepare.py", "--vcf", tmp_path / "in.vcf", "--popmap", tmp_path / "pm.txt", "--ploidy", "haploid", "--source", "A",
               "--regions", "B,C", "--out", tmp_path)
    obs = (tmp_path / "runs" / "main" / "obs.snp").read_text().splitlines()
    assert obs[1].split()[3] == "H" and len(obs) == 2 + len(names)          # one row per specimen, haploid loci
