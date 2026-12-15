#!/usr/bin/env python3
"""Duplicate marking of merged (collapsed) read pairs by both molecule ends.

MarkDuplicates treats an unpaired read as a fragment and compares only its 5' position and strand.
For merged pairs, the read *is* the whole molecule, so two merged reads that share a 5' end but end
at different positions are different molecules. With short museum fragments at useful depth such
coincidences are common, and MarkDuplicates discards them.

This step re-marks the reads of merged read groups (read-group ID ending in --suffix, set by the
mapping step) on the duplicate-marked BAM:
  * key = (library, contig, unclipped start, unclipped end, strand);
  * per key the read with the highest summed base quality is kept, the others are flagged 0x400;
  * MarkDuplicates' flags on merged reads are replaced (a merged fragment cannot be a copy of an
    unmerged pair: copies of one molecule have the same length and therefore merge alike).
Read pairs and reads of other read groups are written unchanged.

Writes OUT (BAM) and {json} with counts.
"""
import argparse
import json
import sys

import pysam

from demorigin_version import VERSION  # noqa: E402

DUP = 0x400


def unclipped(r):
    ct = r.cigartuples or []
    s = r.reference_start - (ct[0][1] if ct and ct[0][0] in (4, 5) else 0)
    e = r.reference_end + (ct[-1][1] if ct and ct[-1][0] in (4, 5) else 0)
    return s, e


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("bam")
    ap.add_argument("out")
    ap.add_argument("--json", required=True)
    ap.add_argument("--suffix", default=".merged", help="read-group ID suffix of merged reads")
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--version", action="version", version=VERSION)
    a = ap.parse_args()

    inp = pysam.AlignmentFile(a.bam, threads=a.threads)
    rgs = inp.header.to_dict().get("RG", [])
    merged_rg = {rg["ID"]: rg.get("LB", rg.get("SM", "")) for rg in rgs if rg["ID"].endswith(a.suffix)}
    stats = {"merged_read_groups": sorted(merged_rg), "merged_reads": 0,
             "marked_by_markduplicates": 0, "marked_both_ends": 0}
    if not merged_rg:
        inp.close()
        stats["note"] = "no merged read groups: BAM unchanged"
        with open(a.json, "w") as fh:
            json.dump(stats, fh, indent=1)
        print("no merged read groups", file=sys.stderr)
        sys.exit(3)      # tells the caller to keep the input BAM

    # pass 1: best read per molecule key
    best = {}
    for r in inp.fetch(until_eof=True):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_paired:
            continue
        try:
            rg = r.get_tag("RG")
        except KeyError:
            continue
        if rg not in merged_rg:
            continue
        stats["merged_reads"] += 1
        stats["marked_by_markduplicates"] += bool(r.flag & DUP)
        s, e = unclipped(r)
        key = (merged_rg[rg], r.reference_id, s, e, r.is_reverse)
        q = r.query_qualities
        score = sum(q) if q is not None else 0
        cur = best.get(key)
        if cur is None or score > cur[0] or (score == cur[0] and r.query_name < cur[1]):
            best[key] = (score, r.query_name)
    keep = {v[1] for v in best.values()}
    inp.close()

    # pass 2: write with merged reads re-marked (secondary/supplementary follow their read)
    inp = pysam.AlignmentFile(a.bam, threads=a.threads)
    out = pysam.AlignmentFile(a.out, "wb", template=inp, threads=a.threads)
    for r in inp.fetch(until_eof=True):
        if not r.is_paired and not r.is_unmapped:
            try:
                rg = r.get_tag("RG")
            except KeyError:
                rg = None
            if rg in merged_rg:
                if r.query_name in keep:
                    r.flag &= ~DUP
                else:
                    r.flag |= DUP
                    if not (r.is_secondary or r.is_supplementary):
                        stats["marked_both_ends"] += 1
        out.write(r)
    out.close()
    inp.close()
    stats["molecules"] = len(best)
    stats["rescued"] = stats["marked_by_markduplicates"] - stats["marked_both_ends"]
    with open(a.json, "w") as fh:
        json.dump(stats, fh, indent=1)
    print(f"merged reads {stats['merged_reads']}: duplicates {stats['marked_by_markduplicates']} (5' only) -> "
          f"{stats['marked_both_ends']} (both ends)", file=sys.stderr)


if __name__ == "__main__":
    main()
