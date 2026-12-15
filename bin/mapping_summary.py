#!/usr/bin/env python3
"""Combine per-sample BAM QC (bam_qc.py) into one table, a damage-profile figure and QC warnings.

Writes read_mapping_qc.tsv, mapping_summary.json and mapping_damage.png / mapping_depth.png.

Damage call: excess C->T at the first 5' base over the interior rate (ct1 - ct_interior).
  * historical sample with excess < --min-damage: little deamination. Either well preserved or most
    reads are modern contaminant DNA; check before trusting its genotypes.
  * non-historical sample with excess >= --max-modern-damage: damage pattern of an old specimen;
    the is_historical/year entry may be wrong (it then missed the read merging and end masking).
"""
import argparse
import csv
import json
import os

from demorigin_version import VERSION  # noqa: E402
from demorigin_io import median  # noqa: E402

COLS = ["sample", "population", "historical", "year", "reads_raw", "trim_retained", "mapping_rate",
        "duplicate_rate", "mean_depth", "read_length_mean", "fragment_length_median", "ct1", "ct_interior",
        "ct1_excess", "ga1", "mask_bp", "mask_reason", "mismatch_interior", "merged_reads", "merged_dups_5prime_only",
        "merged_dups_both_ends", "reads_used_for_damage", "flags"]


def num(x, f="{:.4g}"):
    return "" if x is None else f.format(x)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("jsons", nargs="+")
    ap.add_argument("--min-mapping-rate", type=float, default=0.5)
    ap.add_argument("--min-depth", type=float, default=5.0)
    ap.add_argument("--min-damage", type=float, default=0.01)
    ap.add_argument("--max-modern-damage", type=float, default=0.03)
    ap.add_argument("--min-gt-depth", type=float, default=None, help="--min_gt_depth of the VCF QC (for the depth note)")
    ap.add_argument("--damage-mask-bp", default=None, help="--damage_mask_bp (recorded in the summary)")
    ap.add_argument("--outdir", default=".")
    ap.add_argument("--version", action="version", version=VERSION)
    a = ap.parse_args()

    recs = []
    for p in a.jsons:
        with open(p) as fh:
            recs.append(json.load(fh))
    recs.sort(key=lambda r: (str(r.get("population")), r["sample"]))

    rows, warnings = [], []
    low_map, low_depth, weak_damage, modern_damage = [], [], [], []
    for r in recs:
        ex = None
        if r.get("ct1") is not None and r.get("ct_interior") is not None:
            ex = r["ct1"] - r["ct_interior"]
        flags = []
        if r.get("mapping_rate") is not None and r["mapping_rate"] < a.min_mapping_rate:
            flags.append("low_mapping"); low_map.append(r["sample"])
        if r.get("mean_depth") is not None and r["mean_depth"] < a.min_depth:
            flags.append("low_depth"); low_depth.append(r["sample"])
        if ex is not None:
            if r.get("historical") and ex < a.min_damage:
                flags.append("weak_damage_for_historical"); weak_damage.append(r["sample"])
            if not r.get("historical") and ex >= a.max_modern_damage:
                flags.append("damage_in_modern_sample"); modern_damage.append(r["sample"])
        rows.append({
            "sample": r["sample"], "population": r.get("population", ""),
            "historical": "yes" if r.get("historical") else "no", "year": r.get("year") or "",
            "reads_raw": r.get("reads_raw") or "", "trim_retained": num(r.get("trim_retained")),
            "mapping_rate": num(r.get("mapping_rate")), "duplicate_rate": num(r.get("duplicate_rate")),
            "mean_depth": num(r.get("mean_depth"), "{:.2f}"), "read_length_mean": num(r.get("read_length_mean"), "{:.1f}"),
            "fragment_length_median": r.get("fragment_length_median") or "",
            "ct1": num(r.get("ct1")), "ct_interior": num(r.get("ct_interior")), "ct1_excess": num(ex),
            "ga1": num(r.get("ga1")), "mask_bp": r.get("mask_bp", ""), "mask_reason": r.get("mask_reason", ""),
            "mismatch_interior": num(r.get("mismatch_interior")),
            "merged_reads": r.get("merged_reads") or "", "merged_dups_5prime_only": r.get("merged_dups_5prime_only", ""),
            "merged_dups_both_ends": r.get("merged_dups_both_ends", ""), "reads_used_for_damage": r.get("reads_used", ""),
            "flags": ",".join(flags),
        })
        r["ct1_excess"] = ex

    if low_map:
        warnings.append(f"{len(low_map)} sample(s) map poorly to the reference (< {a.min_mapping_rate:.0%} of reads): "
                        + ", ".join(low_map[:8]) + ("…" if len(low_map) > 8 else "")
                        + ". Herbarium material often carries bacterial/fungal contaminant DNA; a low rate also "
                          "follows from a divergent reference.")
    if low_depth:
        md = f"; genotypes below --min_gt_depth {a.min_gt_depth:g} are set to missing" if a.min_gt_depth else ""
        warnings.append(f"{len(low_depth)} sample(s) have mean depth below {a.min_depth:g}x: "
                        + ", ".join(low_depth[:8]) + ("…" if len(low_depth) > 8 else "")
                        + f"{md}, so expect high missingness for them in the sample QC.")
    if weak_damage:
        warnings.append(f"{len(weak_damage)} historical sample(s) show little C→T damage at read ends "
                        f"(excess < {a.min_damage:g}): " + ", ".join(weak_damage[:8])
                        + ". Either well preserved, or most reads are modern contamination — compare their "
                          "position in the PCA and their clone-check distances with fresh material.")
    if modern_damage:
        warnings.append(f"{len(modern_damage)} sample(s) not marked historical show an ancient-DNA damage pattern "
                        f"(excess ≥ {a.max_modern_damage:g}): " + ", ".join(modern_damage[:8])
                        + ". Check is_historical/year in the samplesheet: unmarked old specimens skip read merging"
                        + (" (their read ends are still masked, from the measured damage)."
                           if str(a.damage_mask_bp).lower() == "auto" else
                           " and end masking, so damage can enter their genotypes as C→T/G→A SNPs."))

    # per population: mapping and read-level divergence from the reference (reference-bias context)
    by_pop = {}
    for p in sorted({str(r.get("population")) for r in recs}):
        rs = [r for r in recs if str(r.get("population")) == p]
        by_pop[p] = {"n": len(rs),
                     "mapping_rate": median([r["mapping_rate"] for r in rs if r.get("mapping_rate") is not None]),
                     "mismatch_interior": median([r["mismatch_interior"] for r in rs if r.get("mismatch_interior") is not None]),
                     "mean_depth": median([r["mean_depth"] for r in rs if r.get("mean_depth") is not None])}

    os.makedirs(a.outdir, exist_ok=True)
    with open(os.path.join(a.outdir, "read_mapping_qc.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    summ = {
        "n_samples": len(recs),
        "n_historical": sum(1 for r in recs if r.get("historical")),
        "median_depth": median([r["mean_depth"] for r in recs if r.get("mean_depth") is not None]),
        "damage_mask_bp": a.damage_mask_bp,
        "mask_bp_by_sample": {r["sample"]: r.get("mask_bp") for r in recs if r.get("mask_bp")},
        "by_population": by_pop,
        "thresholds": {"min_mapping_rate": a.min_mapping_rate, "min_depth": a.min_depth,
                       "min_damage": a.min_damage, "max_modern_damage": a.max_modern_damage},
        "flagged": {"low_mapping": low_map, "low_depth": low_depth, "weak_damage_for_historical": weak_damage,
                    "damage_in_modern_sample": modern_damage},
        "warnings": warnings,
    }
    with open(os.path.join(a.outdir, "mapping_summary.json"), "w") as fh:
        json.dump(summ, fh, indent=1)

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return
    have = [r for r in recs if r.get("ct_5prime")]
    if have:
        fig, axes = plt.subplots(1, 2, figsize=(10, 3.8), sharey=True)
        for r in have:
            col = "#c0392b" if r.get("historical") else "#7f8c8d"
            alpha = 0.9 if r.get("historical") else 0.5
            ct = [v if v is not None else float("nan") for v in r["ct_5prime"]]
            axes[0].plot(range(1, len(ct) + 1), ct, color=col, alpha=alpha, lw=1)
            if r.get("ga_3prime") and any(v is not None for v in r["ga_3prime"]):
                ga = [v if v is not None else float("nan") for v in r["ga_3prime"]]
                axes[1].plot(range(1, len(ga) + 1), ga, color=col, alpha=alpha, lw=1)
        axes[0].set(xlabel="position from 5' end", ylabel="mismatch frequency", title="C→T")
        axes[1].set(xlabel="position from 3' end", title="G→A (merged/single-end reads)")
        axes[1].invert_xaxis()
        from matplotlib.lines import Line2D
        axes[0].legend([Line2D([], [], color="#c0392b"), Line2D([], [], color="#7f8c8d")],
                       ["historical", "modern"], frameon=False)
        fig.tight_layout()
        fig.savefig(os.path.join(a.outdir, "mapping_damage.png"), dpi=150)
        plt.close(fig)
    dep = [r for r in recs if r.get("mean_depth") is not None]
    if dep:
        fig, ax = plt.subplots(figsize=(max(5, 0.25 * len(dep) + 2), 3.5))
        ax.bar(range(len(dep)), [r["mean_depth"] for r in dep],
               color=["#c0392b" if r.get("historical") else "#7f8c8d" for r in dep])
        ax.axhline(a.min_depth, ls="--", color="k", lw=0.8)
        ax.set_xticks(range(len(dep)))
        ax.set_xticklabels([r["sample"] for r in dep], rotation=90, fontsize=7)
        ax.set_ylabel("mean depth (non-duplicate)")
        fig.tight_layout()
        fig.savefig(os.path.join(a.outdir, "mapping_depth.png"), dpi=150)
        plt.close(fig)


if __name__ == "__main__":
    main()
