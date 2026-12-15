"""Reference check of supplied files (bin/check_contigs.py) and damage-aware masking (bin/mask_damage.py)."""
import json

import pytest

from conftest import run_script
from check_contigs import compare, sam_contigs, vcf_contigs

REF = {"ctg1": 1000, "ctg2": 500}


def test_compare_ok_and_differences():
    assert compare(REF, {"ctg1": 1000, "ctg2": 500}) == []
    probs = compare(REF, {"ctg1": 1001, "chrX": 10})
    assert any("differ in length" in p for p in probs) and any("not in the reference" in p for p in probs)
    assert any("missing from the file" in p for p in probs)
    assert compare(REF, {"ctg1": 1000}, allow_subset=True) == []
    assert compare(REF, {}) != []


def test_header_parsers(tmp):
    (tmp / "h.sam").write_text("@HD\tVN:1.6\n@SQ\tSN:ctg1\tLN:1000\n@SQ\tSN:ctg2\tLN:500\n@RG\tID:x\n")
    (tmp / "h.vcf").write_text("##fileformat=VCFv4.2\n##contig=<ID=ctg1,length=1000>\n"
                               "##contig=<ID=ctg2,length=500,assembly=x>\n#CHROM\n")
    assert sam_contigs(tmp / "h.sam") == REF and vcf_contigs(tmp / "h.vcf") == REF


def test_cli_fails_with_message(tmp):
    (tmp / "r.fai").write_text("ctg1\t1000\t0\t60\t61\nctg2\t500\t0\t60\t61\n")
    (tmp / "h.sam").write_text("@SQ\tSN:ctg1\tLN:999\n@SQ\tSN:ctg2\tLN:500\n")
    p = run_script("check_contigs.py", "--fai", tmp / "r.fai", "--sam-header", tmp / "h.sam", "--label", "S1",
                   check=False)
    assert p.returncode == 1 and "S1" in p.stderr and "ctg1 999 vs 1,000 bp" in p.stderr


pysam = pytest.importorskip("pysam")


def masked_quals(tmp, read_seq, reverse, paired, mode="aware", bp=3):
    ref = "C" * 10 + "A" * 20 + "G" * 10                      # 40 bp: C-rich left end, G-rich right end
    (tmp / "ref.fa").write_text(">c1\n" + ref + "\n")
    pysam.faidx(str(tmp / "ref.fa"))
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "c1", "LN": len(ref)}]}
    with pysam.AlignmentFile(str(tmp / "in.bam"), "wb", header=hdr) as out:
        a = pysam.AlignedSegment()
        a.query_name, a.reference_id, a.reference_start = "r", 0, 0
        a.query_sequence = read_seq
        a.query_qualities = pysam.qualitystring_to_array("I" * len(read_seq))
        a.cigartuples = [(0, len(read_seq))]
        a.flag = (16 if reverse else 0) | (1 | 2 | 64 if paired else 0)
        a.mapping_quality = 60
        out.write(a)
    run_script("mask_damage.py", tmp / "in.bam", tmp / "out.bam", "--fasta", tmp / "ref.fa", "--bp", bp,
               "--mode", mode, "--json", tmp / "m.json")
    with pysam.AlignmentFile(str(tmp / "out.bam")) as fh:
        r = next(iter(fh))
    return list(r.query_qualities), json.loads((tmp / "m.json").read_text())


def test_forward_read_masks_T_on_C_at_5prime_and_A_on_G_at_3prime(tmp):
    # positions 0-1 read T on reference C (damage-like), 2 reads C; last two read A on G
    seq = "TTC" + "C" * 7 + "A" * 20 + "G" * 8 + "AA"
    q, st = masked_quals(tmp, seq, reverse=False, paired=False, mode="aware")
    assert [i for i, v in enumerate(q) if v == 0] == [0, 1, 38, 39]
    assert st["bases_masked"] == 4


def test_paired_read_keeps_its_3prime_end(tmp):
    seq = "TTC" + "C" * 7 + "A" * 20 + "G" * 8 + "AA"
    q, _ = masked_quals(tmp, seq, reverse=False, paired=True, mode="aware")
    assert [i for i, v in enumerate(q) if v == 0] == [0, 1]       # 3' end of an unmerged read is not a molecule end


def test_reverse_read_uses_its_own_5prime_end(tmp):
    # reverse strand: the read's 5' end is the right end; damage there shows as A on reference G
    seq = "TT" + "C" * 8 + "A" * 20 + "G" * 8 + "AA"
    q, _ = masked_quals(tmp, seq, reverse=True, paired=False, mode="aware")
    # right end (molecule 5'): A on G -> C->T on the sequenced strand; left end (molecule 3'): T on C -> G->A
    assert [i for i, v in enumerate(q) if v == 0] == [0, 1, 38, 39]


def test_mode_all_masks_whole_tails(tmp):
    q, _ = masked_quals(tmp, "C" * 10 + "A" * 20 + "G" * 10, reverse=False, paired=False, mode="all")
    assert [i for i, v in enumerate(q) if v == 0] == [0, 1, 2, 37, 38, 39]


def test_symmetric_masks_both_alleles_at_damage_prone_positions(tmp):
    # reference C at 0-9: in the 5' tail every read is masked there, whether it shows C (reference) or T
    for seq in ("TTC" + "C" * 7 + "A" * 20 + "G" * 10, "CCC" + "C" * 7 + "A" * 20 + "G" * 10):
        q, _ = masked_quals(tmp, seq, reverse=False, paired=True, mode="symmetric")
        assert [i for i, v in enumerate(q) if v == 0] == [0, 1, 2]


def test_symmetric_ignores_tail_positions_damage_cannot_change(tmp):
    # read starting at reference A (position 10): A/G sites cannot be C->T damage at a 5' end
    ref = "C" * 10 + "A" * 20 + "G" * 10
    (tmp / "ref.fa").write_text(">c1\n" + ref + "\n")
    pysam.faidx(str(tmp / "ref.fa"))
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "c1", "LN": len(ref)}]}
    with pysam.AlignmentFile(str(tmp / "in.bam"), "wb", header=hdr) as out:
        r = pysam.AlignedSegment()
        r.query_name, r.reference_id, r.reference_start = "r", 0, 10
        r.query_sequence = "A" * 20
        r.query_qualities = pysam.qualitystring_to_array("I" * 20)
        r.cigartuples = [(0, 20)]
        r.flag, r.mapping_quality = 1 | 2 | 64, 60
        out.write(r)
    run_script("mask_damage.py", tmp / "in.bam", tmp / "out.bam", "--fasta", tmp / "ref.fa", "--bp", 3, "--mode", "symmetric")
    with pysam.AlignmentFile(str(tmp / "out.bam")) as fh:
        assert 0 not in list(next(iter(fh)).query_qualities)
