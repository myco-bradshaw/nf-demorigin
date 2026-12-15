#!/usr/bin/env python3
"""Per-sample alignment QC for the variant-calling route: mapping, duplication, depth and DNA damage.

Mapping and duplicate counts come from `samtools stats` (run beforehand, passed with --stats).
Damage: for up to --max-reads primary, non-duplicate alignments with MAPQ >= --min-mapq, every
read base is compared with the reference, in the orientation of the sequenced molecule:

  * C->T frequency by distance from the 5' end (C positions in the reference that read as T);
  * G->A frequency by distance from the 3' end, for single-end/merged reads only (in unmerged pairs
    the 3' end of a read is not the end of the molecule).

Ancient / museum DNA shows elevated C->T at position 1 that decays over ~5-10 bases; modern DNA is
flat. Writes {out}.bam_qc.json (one sample).
"""
import argparse
import json
import re
import sys

from demorigin_version import VERSION  # noqa: E402
COMP = str.maketrans("ACGTN", "TGCAN")


def parse_stats(path):
    sn = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("SN\t"):
                _, key, val = line.rstrip("\n").split("\t")[:3]
                key = key.rstrip(":")
                try:
                    sn[key] = float(val)
                except ValueError:
                    pass
    return sn


def damage(bam_path, fasta_path, max_reads, min_mapq, positions):
    import pysam
    bam = pysam.AlignmentFile(bam_path)
    fa = pysam.FastaFile(fasta_path)
    c5 = [0] * positions      # reference C at 5' distance i
    ct5 = [0] * positions     # ... read as T
    g3 = [0] * positions
    ga3 = [0] * positions
    other = [0, 0]            # all other mismatches / all compared bases (interior baseline)
    n = 0
    lengths = []
    ref_cache = {}
    for r in bam.fetch(until_eof=True):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate or r.mapping_quality < min_mapq:
            continue
        seq = r.query_sequence
        if not seq:
            continue
        rname = r.reference_name
        if rname not in ref_cache:
            if len(ref_cache) > 4:
                ref_cache.clear()
            ref_cache[rname] = fa.fetch(rname).upper()
        ref = ref_cache[rname]
        L = r.query_length
        fragment_end = not r.is_paired     # merged or single-end: both read ends are molecule ends
        if fragment_end:
            lengths.append(L)
        for qpos, rpos in r.get_aligned_pairs(matches_only=True):
            rb = ref[rpos]
            qb = seq[qpos].upper()
            if r.is_reverse:      # back to the orientation of the sequenced strand
                rb, qb = rb.translate(COMP), qb.translate(COMP)
                d5, d3 = L - 1 - qpos, qpos
            else:
                d5, d3 = qpos, L - 1 - qpos
            if d5 < positions and rb == "C":
                c5[d5] += 1
                ct5[d5] += qb == "T"
            if fragment_end and d3 < positions and rb == "G":
                g3[d3] += 1
                ga3[d3] += qb == "A"
            if d5 >= positions and d3 >= positions and rb in "ACGT" and qb in "ACGT":
                other[1] += 1
                other[0] += rb != qb
        n += 1
        if n >= max_reads:
            break
    f = lambda a, b: [x / y if y else None for x, y in zip(a, b)]
    ct, ga = f(ct5, c5), f(ga3, g3)
    interior = [x for x in ct[10:] if x is not None]
    lengths.sort()
    return {
        "reads_used": n,
        "ct_5prime": ct,
        "ga_3prime": ga,
        "ct1": ct[0],
        "ga1": ga[0] if g3[0] else None,
        "ct_interior": sum(interior) / len(interior) if interior else None,
        "mismatch_interior": other[0] / other[1] if other[1] else None,
        "fragment_length_median": lengths[len(lengths) // 2] if lengths else None,
        "n_fragment_reads": len(lengths),
        "c_at_5prime_1": c5[0],
        "g_at_3prime_1": g3[0],
    }


MIN_INFORMATIVE = 500   # reference C (G) positions observed at the first (last) base needed to trust a profile


def choose_mask(res, mode, threshold, max_bp, historical):
    """Read-end bases to mask before calling.

    auto: the damage tail measured for this sample: the furthest position from either molecule end
          whose excess C->T (5') or G->A (3', merged/single-end reads) over the interior rate is still
          >= threshold, capped at max_bp. Applies to every sample, so an unlabelled old specimen is
          masked too, and an undamaged historical one is not trimmed needlessly. Without enough reads
          to measure a profile, historical samples fall back to 3 bp and others to 0.
    N:    a fixed N for historical samples, 0 for the others.
    """
    def tail(prof, base):
        if not prof or base is None:
            return 0
        n = 0
        for i, v in enumerate(prof):
            if v is not None and v - base >= threshold:
                n = i + 1
        return min(n, max_bp)

    if str(mode).lower() != "auto":
        n = int(mode)
        return (n if historical else 0), "fixed" if historical else "fixed (not historical)", None, None
    base = res.get("ct_interior")
    n5 = tail(res.get("ct_5prime"), base) if (res.get("c_at_5prime_1") or 0) >= MIN_INFORMATIVE else None
    n3 = tail(res.get("ga_3prime"), base) if (res.get("g_at_3prime_1") or 0) >= MIN_INFORMATIVE else None
    if n5 is None and n3 is None:
        return (3 if historical else 0), "too few reads to measure damage: default", None, None
    n = max(n5 or 0, n3 or 0)
    return n, "measured damage tail", n5, n3


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bam", required=True)
    ap.add_argument("--stats", required=True, help="samtools stats output for the same BAM")
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--fai", required=True)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--population", default="")
    ap.add_argument("--historical", default="false")
    ap.add_argument("--year", default="")
    ap.add_argument("--fastp", nargs="*", default=[], help="fastp JSON reports of this sample's units")
    ap.add_argument("--dedup", default=None, help="dedup_merged.py JSON (merged reads re-marked by both ends)")
    ap.add_argument("--max-reads", type=int, default=200000)
    ap.add_argument("--min-mapq", type=int, default=20)
    ap.add_argument("--positions", type=int, default=25)
    ap.add_argument("--mask-mode", default="auto", help="'auto' (from the damage profile) or a fixed number of bases")
    ap.add_argument("--mask-threshold", type=float, default=0.01, help="auto: mask positions whose excess damage is >= this")
    ap.add_argument("--mask-max", type=int, default=10, help="auto: never mask more than this many bases per end")
    ap.add_argument("--out", required=True)
    ap.add_argument("--version", action="version", version=VERSION)
    a = ap.parse_args()

    sn = parse_stats(a.stats)
    genome = 0
    with open(a.fai) as fh:
        for line in fh:
            genome += int(line.split("\t")[1])
    raw = sn.get("raw total sequences", 0) - sn.get("filtered sequences", 0)
    mapped = sn.get("reads mapped", 0)
    dup = sn.get("reads duplicated", 0)
    bases = sn.get("bases mapped (cigar)", 0)
    dup_frac = dup / mapped if mapped else None
    # depth of usable (non-duplicate) bases; duplicates are spread evenly enough for this summary
    depth = bases * (1 - (dup_frac or 0)) / genome if genome else None

    reads_in = reads_kept = 0
    for p in a.fastp:
        with open(p) as fh:
            js = json.load(fh)
        reads_in += js["summary"]["before_filtering"]["total_reads"]
        # passed_filter_reads counts reads before merging (a merged pair stays 2), unlike after_filtering
        reads_kept += js.get("filtering_result", {}).get("passed_filter_reads",
                                                          js["summary"]["after_filtering"]["total_reads"])

    res = {
        "sample": a.sample,
        "population": a.population,
        "historical": a.historical.lower() in ("true", "1", "yes"),
        "year": a.year if re.fullmatch(r"\d{4}", a.year or "") else None,
        "reads_raw": reads_in or None,
        "reads_after_trimming": reads_kept or None,
        "trim_retained": reads_kept / reads_in if reads_in else None,
        "alignments": raw,
        "reads_mapped": mapped,
        "mapping_rate": mapped / raw if raw else None,
        "duplicate_rate": dup_frac,
        "mean_depth": depth,
        "insert_size_mean": sn.get("insert size average") or None,
        "read_length_mean": sn.get("average length") or None,
        "genome_length": genome,
    }
    if a.dedup:
        try:
            with open(a.dedup) as fh:
                dd = json.load(fh)
            res.update({"merged_reads": dd.get("merged_reads"),
                        "merged_dups_5prime_only": dd.get("marked_by_markduplicates"),
                        "merged_dups_both_ends": dd.get("marked_both_ends")})
        except (OSError, ValueError):
            pass
    res.update(damage(a.bam, a.fasta, a.max_reads, a.min_mapq, a.positions))
    n, why, n5, n3 = choose_mask(res, a.mask_mode, a.mask_threshold, a.mask_max, res["historical"])
    res.update({"mask_bp": n, "mask_reason": why, "damage_tail_5prime": n5, "damage_tail_3prime": n3,
                "mask_mode": str(a.mask_mode), "mask_threshold": a.mask_threshold})
    with open(f"{a.out}.bam_qc.json", "w") as fh:
        json.dump(res, fh, indent=1)
    ct1 = res["ct1"]
    print(f"{a.sample}: mapped {res['mapping_rate'] or 0:.3f}, dup {res['duplicate_rate'] or 0:.3f}, "
          f"depth {res['mean_depth'] or 0:.1f}x, C->T pos1 {ct1 if ct1 is not None else float('nan'):.4f}, mask {n} bp ({why})",
          file=sys.stderr)


if __name__ == "__main__":
    main()
