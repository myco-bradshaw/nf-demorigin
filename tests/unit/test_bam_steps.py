"""Both-end duplicate marking of merged reads (bin/dedup_merged.py) and callable sites from GVCFs
(bin/callable_sites.py), on tiny synthetic files."""
import json
import subprocess

import pytest

from conftest import needs, run_script

pysam = pytest.importorskip("pysam")

REF_LEN = 2000


RGS = [{"ID": "s.1.merged", "SM": "s", "LB": "libA"}, {"ID": "s.1", "SM": "s", "LB": "libA"},
       {"ID": "s.2.merged", "SM": "s", "LB": "libB"}]


def make_bam(path, reads, rgs=RGS):
    """reads: (name, rg, pos, length, reverse, paired, dup_flag, qual)"""
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "c1", "LN": REF_LEN}], "RG": rgs}
    with pysam.AlignmentFile(path, "wb", header=header) as out:
        for name, rg, pos, ln, rev, paired, dup, q in sorted(reads, key=lambda r: r[2]):
            a = pysam.AlignedSegment()
            a.query_name, a.reference_id, a.reference_start = name, 0, pos
            a.query_sequence = "A" * ln
            a.query_qualities = pysam.qualitystring_to_array(chr(33 + q) * ln)
            a.cigartuples = [(0, ln)]
            a.mapping_quality = 60
            a.flag = (16 if rev else 0) | (1 | 2 | 64 if paired else 0) | (1024 if dup else 0)
            if paired:
                a.next_reference_id, a.next_reference_start, a.template_length = 0, pos + 100, 200
            a.set_tag("RG", rg)
            out.write(a)


def flags(path):
    with pysam.AlignmentFile(path) as fh:
        return {r.query_name: bool(r.flag & 1024) for r in fh}


def test_merged_reads_marked_by_both_ends(tmp):
    bam = tmp / "in.bam"
    make_bam(bam, [
        # same start, different end: two molecules (MarkDuplicates had marked one)
        ("m1", "s.1.merged", 100, 50, False, False, False, 30),
        ("m2", "s.1.merged", 100, 60, False, False, True, 30),
        # same start and end: copies; the better quality one is kept
        ("m3", "s.1.merged", 300, 50, False, False, False, 20),
        ("m4", "s.1.merged", 300, 50, False, False, False, 35),
        # same coordinates but other strand: a different molecule
        ("m5", "s.1.merged", 300, 50, True, False, False, 30),
        # same coordinates, other library: not a copy
        ("m6", "s.2.merged", 300, 50, False, False, True, 30),
        # a read pair keeps whatever MarkDuplicates decided
        ("p1", "s.1", 500, 80, False, True, True, 30),
    ])
    run_script("dedup_merged.py", bam, tmp / "out.bam", "--json", tmp / "d.json")
    f = flags(tmp / "out.bam")
    assert f == {"m1": False, "m2": False, "m3": True, "m4": False, "m5": False, "m6": False, "p1": True}
    d = json.loads((tmp / "d.json").read_text())
    assert d["merged_reads"] == 6 and d["marked_by_markduplicates"] == 2 and d["marked_both_ends"] == 1


def test_no_merged_read_groups_leaves_bam(tmp):
    bam = tmp / "in.bam"
    make_bam(bam, [("p1", "s.1", 500, 80, False, True, False, 30)], rgs=[RGS[1]])
    p = run_script("dedup_merged.py", bam, tmp / "out.bam", "--json", tmp / "d.json", check=False)
    assert p.returncode == 3 and not (tmp / "out.bam").exists()


# ---------------------------------------------------------------- callable sites
def gvcf(path, sample, blocks):
    """blocks: (start1, end1, min_dp, gq)  reference blocks."""
    lines = ["##fileformat=VCFv4.2", f"##contig=<ID=c1,length={REF_LEN}>",
             '##INFO=<ID=END,Number=1,Type=Integer,Description="e">',
             '##FORMAT=<ID=GT,Number=1,Type=String,Description="g">',
             '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="q">',
             '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="d">',
             '##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description="m">',
             f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}"]
    for s, e, dp, gq in blocks:
        lines.append(f"c1\t{s}\t.\tA\t<NON_REF>\t.\t.\tEND={e}\tGT:DP:GQ:MIN_DP\t0/0:{dp}:{gq}:{dp}")
    plain = path.with_suffix("")
    plain.write_text("\n".join(lines) + "\n")
    subprocess.run(["bcftools", "view", "-Oz", "-o", str(path), str(plain)], check=True)
    subprocess.run(["bcftools", "index", "-t", str(path)], check=True)
    return path


@needs("bcftools")
def test_callable_sites_counts(tmp):
    (tmp / "ref.fa.fai").write_text(f"c1\t{REF_LEN}\t4\t60\t61\n")
    g = [gvcf(tmp / "a.g.vcf.gz", "a", [(1, 1000, 10, 30), (1001, 2000, 2, 30)]),     # callable 1-1000
         gvcf(tmp / "b.g.vcf.gz", "b", [(1, 500, 10, 5), (501, 2000, 10, 30)]),       # callable 501-2000
         gvcf(tmp / "c.g.vcf.gz", "c", [(1, 2000, 10, 30)]),                          # callable everywhere
         gvcf(tmp / "d.g.vcf.gz", "d", [(1, 1500, 10, 30), (1501, 2000, 1, 1)])]      # callable 1-1500
    (tmp / "pm.txt").write_text("a\tP1\nb\tP1\nc\tP2\nd\tP2\n")
    run_script("callable_sites.py", "--gvcfs", *g, "--samples", "a", "b", "c", "d", "--popmap", tmp / "pm.txt",
               "--fai", tmp / "ref.fa.fai", "--min-dp", 4, "--min-gq", 20, "--pop-call-rate", 1.0,
               "--max-depth-factor", 100, "--out", tmp / "cs")
    r = json.loads((tmp / "cs.json").read_text())
    assert r["by_sample"] == {"a": 1000, "b": 1500, "c": 2000, "d": 1500}
    assert r["by_population"]["P1"]["callable_bp"] == 500       # both a and b: 501-1000
    assert r["by_population"]["P2"]["callable_bp"] == 1500      # c and d: 1-1500
    assert r["joint_callable_bp"] == 500


@needs("bcftools")
def test_callable_sites_call_rate_half(tmp):
    (tmp / "ref.fa.fai").write_text(f"c1\t{REF_LEN}\t4\t60\t61\n")
    g = [gvcf(tmp / "a.g.vcf.gz", "a", [(1, 1000, 10, 30), (1001, 2000, 2, 30)]),
         gvcf(tmp / "b.g.vcf.gz", "b", [(1, 500, 10, 5), (501, 2000, 10, 30)])]
    (tmp / "pm.txt").write_text("a\tP1\nb\tP1\n")
    run_script("callable_sites.py", "--gvcfs", *g, "--samples", "a", "b", "--popmap", tmp / "pm.txt",
               "--fai", tmp / "ref.fa.fai", "--pop-call-rate", 0.5, "--max-depth-factor", 100, "--out", tmp / "cs")
    assert json.loads((tmp / "cs.json").read_text())["joint_callable_bp"] == 2000   # either sample suffices


@needs("bcftools")
def test_callable_sites_per_sample_only(tmp):
    (tmp / "ref.fa.fai").write_text(f"c1\t{REF_LEN}\t4\t60\t61\n")
    g = [gvcf(tmp / "a.g.vcf.gz", "a", [(1, 1000, 10, 30), (1001, 2000, 2, 30)]),
         gvcf(tmp / "b.g.vcf.gz", "b", [(1, 500, 10, 5), (501, 2000, 10, 30)])]
    (tmp / "pm.txt").write_text("a\tP1\nb\tP2\n")
    run_script("callable_sites.py", "--gvcfs", *g, "--samples", "a", "b", "--popmap", tmp / "pm.txt",
               "--fai", tmp / "ref.fa.fai", "--per-sample-only", "--out", tmp / "cs")
    r = json.loads((tmp / "cs.json").read_text())
    assert r["by_sample"] == {"a": 1000, "b": 1500} and "joint_callable_bp" not in r


@needs("bcftools")
def test_callable_sites_uses_site_filter_depth_cap(tmp):
    (tmp / "ref.fa.fai").write_text(f"c1\t{REF_LEN}\t4\t60\t61\n")
    g = [gvcf(tmp / "a.g.vcf.gz", "a", [(1, 2000, 10, 30)]), gvcf(tmp / "b.g.vcf.gz", "b", [(1, 1000, 10, 30), (1001, 2000, 4, 30)])]
    (tmp / "pm.txt").write_text("a\tP1\nb\tP1\n")
    (tmp / "sf.tsv").write_text("step\tsites_remaining\tdescription\nsite_depth\t9\texclude INFO/DP > 15 (median 14 x 2.0)\n")
    run_script("callable_sites.py", "--gvcfs", *g, "--samples", "a", "b", "--popmap", tmp / "pm.txt", "--fai",
               tmp / "ref.fa.fai", "--pop-call-rate", 0.5, "--site-filter-summary", tmp / "sf.tsv", "--out", tmp / "cs")
    r = json.loads((tmp / "cs.json").read_text())
    # summed depth 20 on 1-1000 (> 15: excluded), 14 on 1001-2000 (kept)
    assert r["depth_cap"] == 15 and "VCF_SITE_FILTER" in r["depth_cap_source"] and r["joint_callable_bp"] == 1000


@needs("bcftools")
def test_callable_sites_indel_windows_and_survival(tmp):
    (tmp / "ref.fa.fai").write_text(f"c1\t{REF_LEN}\t4\t60\t61\n")
    g = [gvcf(tmp / "a.g.vcf.gz", "a", [(1, 2000, 10, 30)]), gvcf(tmp / "b.g.vcf.gz", "b", [(1, 2000, 10, 30)])]
    (tmp / "pm.txt").write_text("a\tP1\nb\tP2\n")
    # raw joint VCF: a SNP (kept), a 3-bp deletion at 500 (span 500-502), a multiallelic SNP at 1500
    lines = ["##fileformat=VCFv4.2", f"##contig=<ID=c1,length={REF_LEN}>",
             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
             "c1\t100\t.\tA\tG\t50\t.\t.", "c1\t500\t.\tACG\tA\t50\t.\t.", "c1\t1500\t.\tA\tC,T\t50\t.\t."]
    (tmp / "raw.vcf").write_text("\n".join(lines) + "\n")
    (tmp / "sf.tsv").write_text("step\tsites_remaining\tdescription\nbiallelic_snps\t200\tx\n"
                                "site_quality\t180\texclude: QUAL<30\nsite_depth\t180\texclude INFO/DP > 1000 (median 20 x 2.0)\n")
    run_script("callable_sites.py", "--gvcfs", *g, "--samples", "a", "b", "--popmap", tmp / "pm.txt", "--fai",
               tmp / "ref.fa.fai", "--vcf", tmp / "raw.vcf", "--snp-gap", 5, "--site-filter-summary", tmp / "sf.tsv",
               "--out", tmp / "cs")
    r = json.loads((tmp / "cs.json").read_text())
    # deletion: positions 495-507 (13 bp); multiallelic: 1 bp
    assert r["removed_near_indels"] == 14 and r["joint_callable_bp"] == 2000 - 14
    assert r["by_population"]["P1"]["callable_bp"] == 2000 - 14
    assert abs(r["site_quality_snp_survival"] - 0.9) < 1e-9


@needs("bcftools")
def test_callable_sites_max_missing_counts_outgroup(tmp):
    (tmp / "ref.fa.fai").write_text(f"c1\t{REF_LEN}\t4\t60\t61\n")
    g = [gvcf(tmp / "a.g.vcf.gz", "a", [(1, 2000, 10, 30)]),
         gvcf(tmp / "o.g.vcf.gz", "o", [(1, 1000, 10, 30), (1001, 2000, 1, 1)])]
    (tmp / "pm.txt").write_text("a\tP1\no\tOUT\n")
    run_script("callable_sites.py", "--gvcfs", *g, "--samples", "a", "o", "--popmap", tmp / "pm.txt", "--outgroup", "OUT",
               "--fai", tmp / "ref.fa.fai", "--max-missing", 0.0, "--max-depth-factor", 100, "--out", tmp / "cs")
    # F_MISSING <= 0 over both samples: only where the outgroup is called too
    assert json.loads((tmp / "cs.json").read_text())["joint_callable_bp"] == 1000
