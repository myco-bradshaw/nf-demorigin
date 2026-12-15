#!/usr/bin/env python3
"""Damage-aware masking of read ends before variant calling.

Postmortem deamination turns C into T near the 5' end of a molecule (and, in double-stranded
libraries, G into A near the 3' end). Within N bases of a molecule end (in the orientation of the
sequenced strand: the 5' end of every read; the 3' end of merged / single-end reads, whose 3' end is
the molecule end), base quality is set to 0 by one of three rules:

  --mode aware (default): only bases that could be deamination, T where the reference has C (5') and
      A where it has G (3'). Fewest bases masked (~2% of tail bases in the test data). Allele-asymmetric
      in principle: at C/T and G/A polymorphisms alt reads in the tail lose their evidence and reference
      reads do not, and damage turning a real C allele into a reference T is not caught. Expected pull
      toward the reference at transition hets ~1-2%; not measurable in the test data (reference share at
      true transition hets of the historical samples 0.501). GENOTYPE_QC measures it on your data
      (historical samples' reference share at transition vs transversion hets).
  --mode symmetric: every read at tail positions where damage can act (reference C or T at the 5' end,
      G or A at the 3' end), whatever base it shows, so both alleles lose the same evidence. About half
      of the tail bases; in the test data het recall of the historical samples fell 0.93 -> 0.88 and
      missingness rose ~5 points. Use it when GENOTYPE_QC reports a transition reference excess.
  --mode all: every tail base.

Bases with quality 0 are below HaplotypeCaller's --min-base-quality-score, so they give no evidence.
Alignments and sequences are unchanged.

  mask_damage.py IN.bam OUT.bam --fasta ref.fa --bp N [--mode aware|symmetric|all] [--json stats.json]
"""
import argparse
import json
import sys

import pysam

from demorigin_version import VERSION  # noqa: E402

COMP = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("bam")
    ap.add_argument("out")
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--bp", type=int, required=True, help="bases from each molecule end")
    ap.add_argument("--mode", choices=("aware", "symmetric", "all"), default="aware")
    ap.add_argument("--json", default=None)
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--version", action="version", version=VERSION)
    a = ap.parse_args()

    fa = pysam.FastaFile(a.fasta)
    inp = pysam.AlignmentFile(a.bam, threads=a.threads)
    out = pysam.AlignmentFile(a.out, "wb", template=inp, threads=a.threads)
    n = a.bp
    st = {"reads": 0, "bases_in_tails": 0, "bases_masked": 0, "mode": a.mode, "bp": n}
    ref_name, ref = None, None
    for r in inp.fetch(until_eof=True):
        if n <= 0 or r.is_unmapped or r.query_sequence is None:
            out.write(r)
            continue
        if r.reference_name != ref_name:
            ref_name, ref = r.reference_name, fa.fetch(r.reference_name).upper()
        seq = r.query_sequence.upper()
        L = len(seq)
        q = r.query_qualities
        if q is None:
            out.write(r)
            continue
        fragment = not r.is_paired
        changed = False
        for qpos, rpos in r.get_aligned_pairs(matches_only=True):
            # distance from the molecule ends, in the orientation of the sequenced strand
            d5 = (L - 1 - qpos) if r.is_reverse else qpos
            d3 = qpos if r.is_reverse else (L - 1 - qpos)
            in5, in3 = d5 < n, fragment and d3 < n
            if not (in5 or in3):
                continue
            st["bases_in_tails"] += 1
            rb, qb = ref[rpos], seq[qpos]
            if r.is_reverse:
                rb, qb = COMP.get(rb, "N"), COMP.get(qb, "N")
            if a.mode == "all":
                hit = True
            elif a.mode == "symmetric":   # by reference base class: the same for both alleles
                hit = (in5 and rb in ("C", "T")) or (in3 and rb in ("G", "A"))
            else:                         # aware: only the damage-direction mismatch
                hit = (in5 and rb == "C" and qb == "T") or (in3 and rb == "G" and qb == "A")
            if hit:
                if q[qpos] != 0:
                    q[qpos] = 0
                    st["bases_masked"] += 1
                    changed = True
        if changed:
            r.query_qualities = q
        st["reads"] += 1
        out.write(r)
    out.close()
    inp.close()
    st["masked_share_of_tail_bases"] = st["bases_masked"] / st["bases_in_tails"] if st["bases_in_tails"] else 0.0
    if a.json:
        with open(a.json, "w") as fh:
            json.dump(st, fh, indent=1)
    print(f"{st['reads']} reads: {st['bases_masked']} of {st['bases_in_tails']} tail bases masked ({a.mode})",
          file=sys.stderr)


if __name__ == "__main__":
    main()
