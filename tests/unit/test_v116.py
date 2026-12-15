"""1.16: per-sample ploidy (haploid samples among diploid ones)."""
import gzip
import os
import sys

import numpy as np
import pytest

from conftest import run_script

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "scripts"))

HEADER = ("##fileformat=VCFv4.2\n##contig=<ID=c1,length=100000>\n"
          '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
          "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tD1\tD2\tH1\tH2\n")


def mixed_vcf(path, rows):
    """rows: lists of 4 genotypes (D1 D2 diploid, H1 H2 haploid)."""
    with gzip.open(path, "wt") as fh:
        fh.write(HEADER)
        for i, g in enumerate(rows):
            fh.write(f"c1\t{100 * (i + 1)}\t.\tA\tC\t50\tPASS\t.\tGT\t" + "\t".join(g) + "\n")


def test_allele_counts_count_haploid_samples_once(tmp):
    from demorigin_tools import load_counts
    mixed_vcf(tmp / "m.vcf.gz", [["0/1", "1/1", "1", "0"], ["0/0", "0/1", ".", "1"]])
    pm = {"D1": "A", "D2": "A", "H1": "A", "H2": "A"}
    d = load_counts(str(tmp / "m.vcf.gz"), pm, ["A"])
    assert d["n"]["A"].tolist() == [6, 5]           # 2 + 2 + 1 + 1, then H1 missing
    assert d["d"]["A"].tolist() == [4, 2]


def test_sample_qc_puts_haploid_calls_on_the_diploid_scale(tmp):
    import vcf_sample_qc as vq
    mixed_vcf(tmp / "m.vcf.gz", [["0/0", "1/1", "1", "0"], ["1/1", "0/0", "1", "0"], ["0/1", "0/1", "0", "1"]])
    vq.SAMPLE_PLOIDY.clear()
    names, G, pmax, total = vq.load_dosages(str(tmp / "m.vcf.gz"), 100, "auto", 1)
    i = {n: k for k, n in enumerate(names)}
    assert pmax == 2
    assert G[i["H1"]].tolist() == [2, 2, 0] and G[i["H2"]].tolist() == [0, 0, 2]
    assert vq.SAMPLE_PLOIDY["H1"] == 1 and vq.SAMPLE_PLOIDY["D1"] == 2
    D, _ = vq.pairwise_distance(G, pmax, 1)
    # H1 carries the alt allele where D2 is 1/1 at site 1: same genotype -> no distance there
    assert D[i["H1"], i["D2"]] == pytest.approx((0 + 2 + 1) / 3 / 2)


def test_clonality_scales_haploid_calls(tmp):
    import clonality
    mixed_vcf(tmp / "m.vcf.gz", [["0/0", "1/1", "1", "0"]])
    samples, G, _, _ = clonality.load(str(tmp / "m.vcf.gz"), "2")
    assert dict(zip(samples, G[:, 0].tolist())) == {"D1": 0, "D2": 2, "H1": 2, "H2": 0}


def test_genotype_qc_divergence_uses_each_samples_ploidy(tmp):
    with gzip.open(tmp / "m.vcf.gz", "wt") as fh:
        fh.write(HEADER.replace('Description="Genotype">\n', 'Description="Genotype">\n'
                                '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="AD">\n'))
        for i in range(10):
            fh.write(f"c1\t{100 * (i + 1)}\t.\tA\tC\t50\tPASS\t.\tGT:AD\t1/1:0,9\t0/0:9,0\t1:0,9\t0:9,0\n")
    (tmp / "pm.txt").write_text("D1\tA\nD2\tA\nH1\tA\nH2\tA\n")
    run_script("genotype_qc.py", "--vcf", tmp / "m.vcf.gz", "--popmap", tmp / "pm.txt", "--out", tmp / "g")
    import csv
    rows = {r["sample"]: r for r in csv.DictReader(open(tmp / "g_samples.tsv"), delimiter="\t")}
    # all-alt diploid and all-alt haploid sample are equally divergent from the reference
    assert float(rows["D1"]["divergence_from_reference"]) == pytest.approx(float(rows["H1"]["divergence_from_reference"]))
    assert rows["H1"]["ploidy"] == "1" and rows["D1"]["ploidy"] == "2"


def test_museum_bias_simulates_haploid_samples_as_one_chromosome():
    pytest.importorskip("msprime")
    import demes
    import museum_bias as mb
    b = demes.Builder(time_units="generations")
    b.add_deme("A", epochs=[dict(start_size=1000)])
    g = b.resolve()
    des = {"A": [("d1", 0.0), ("d2", 0.0), ("h1", 0.0)]}
    fs = mb.simulate_fs(g, des, [5], True, 1e-7, 1e-8, 2e5, 1e5, 1, {None: 2, "h1": 1})
    assert fs.shape == (6,)                     # 2 + 2 + 1 chromosomes
    with pytest.raises(Exception):
        mb.simulate_fs(g, des, [6], True, 1e-7, 1e-8, 2e5, 1e5, 1, {None: 2, "h1": 1})


def test_samplesheet_ploidy_column(tmp):
    import subprocess
    for n in ("A1_R1.fq.gz", "A1_R2.fq.gz", "H1_R1.fq.gz", "H1_R2.fq.gz"):
        (tmp / n).write_bytes(b"")
    (tmp / "m.tsv").write_text("sample\tpop\tploidy\nA1\tP\tdiploid\nH1\tP\tmonokaryon\n")
    p = subprocess.run([sys.executable, os.path.join(ROOT, "scripts", "make_samplesheet.py"), "reads", "--reads",
                        str(tmp), "--metadata", str(tmp / "m.tsv"), "--out", str(tmp / "s.tsv"), "--min-per-pop", "1"],
                       capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    lines = (tmp / "s.tsv").read_text().splitlines()
    assert lines[0].split("\t")[-1] == "ploidy"
    got = {ln.split("\t")[0]: ln.split("\t")[-1] for ln in lines[1:]}
    assert got == {"A1": "diploid", "H1": "haploid"} and "haploid samples (1): H1" in p.stderr
    # conflicting ploidy across a sample's rows is an error
    (tmp / "bad.tsv").write_text("\t".join(["sample", "population", "fastq_1", "fastq_2", "bam", "is_historical",
                                            "year", "library", "gvcf", "ploidy"]) + "\n"
                                 + f"H1\tP\t{tmp}/H1_R1.fq.gz\t\t\t\t\t\t\thaploid\n"
                                 + f"H1\tP\t{tmp}/A1_R1.fq.gz\t\t\t\t\t\t\tdiploid\n")
    p = subprocess.run([sys.executable, os.path.join(ROOT, "scripts", "make_samplesheet.py"), "check",
                        str(tmp / "bad.tsv")], capture_output=True, text=True)
    assert p.returncode == 1 and "disagree on ploidy" in p.stderr


def test_slow_model_evaluations_time_out(monkeypatch):
    import time
    import gadma_ci as gc
    monkeypatch.setattr(gc, "build", lambda d0, params, u: (time.sleep(5), None)[1])
    monkeypatch.setitem(gc._CTX, "d0", {})
    monkeypatch.setitem(gc._CTX, "params", [])
    monkeypatch.setitem(gc._CTX, "eval_timeout", 0.3)
    t = time.time()
    r = gc._eval_one(np.zeros(1))
    assert isinstance(r, TimeoutError) and time.time() - t < 2


def test_refit_objective_skips_the_gradient_at_failed_points():
    import gadma_ci_refit as cr

    class Ev:
        cache = {}
        calls = 0

        def batch(self, us):
            self.calls += len(us)
            return [ValueError("bad")] * len(us)
    ev = Ev()
    f, g = cr.make_objective(ev, None, np.zeros(5), list(range(5)))(np.zeros(5))
    assert f == cr.PENALTY and ev.calls == 1


def test_refit_objective_with_a_pool_returns_the_penalty_for_failed_points():
    import gadma_ci_refit as cr

    class Ev:
        cache = {}
        pool = object()          # a pool: the batch is evaluated at once
        calls = 0

        def batch(self, us):
            self.calls += 1
            return [ValueError("bad")] * len(us)
    ev = Ev()
    f, g = cr.make_objective(ev, None, np.zeros(3), [0, 1, 2])(np.zeros(3))
    assert f == cr.PENALTY and ev.calls == 1


def test_genotype_qc_haploid_list_for_diploid_coded_vcf(tmp):
    with gzip.open(tmp / "m.vcf.gz", "wt") as fh:
        fh.write(HEADER.replace('Description="Genotype">\n', 'Description="Genotype">\n'
                                '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="AD">\n'))
        for i in range(10):
            fh.write(f"c1\t{100 * (i + 1)}\t.\tA\tC\t50\tPASS\t.\tGT:AD\t1/1:0,9\t0/1:5,5\t1/1:0,9\t0/1:3,6\n")
    (tmp / "pm.txt").write_text("D1\tA\nD2\tA\nH1\tA\nH2\tA\n")
    (tmp / "hap.txt").write_text("H1\nH2\n")
    run_script("genotype_qc.py", "--vcf", tmp / "m.vcf.gz", "--popmap", tmp / "pm.txt", "--haploid", tmp / "hap.txt",
               "--out", tmp / "g")
    import csv
    rows = {r["sample"]: r for r in csv.DictReader(open(tmp / "g_samples.tsv"), delimiter="\t")}
    assert rows["H1"]["ploidy"] == "1" and rows["H2"]["het_calls"] == "0"
    assert float(rows["H2"]["missing_frac"]) == 1.0 and rows["D2"]["het_calls"] == "10"
