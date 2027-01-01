#!/usr/bin/env python3
"""Refine the populations of a finished demorigin run before the next one.

An SFS model treats each population as one randomly mating group. A region that holds several separately
introduced lineages, or related samples, breaks that: the pooled spectrum fits no single-population history.
This script reads a finished run's results and writes the population changes for the next run:

  * a region with more than one lineage on the sample tree (structure/introductions_*) is split into its
    lineages, <region>_L1, <region>_L2, ... (the same labels the lineage-dating step uses);
  * a lineage (or region) with fewer than --min-samples samples is left out of the population models
    (GADMA, psi/TDOA, the diversity cline): one or two specimens are no population spectrum;
  * --drop-regions leaves whole regions out of those models; --keep-regions never splits them;
  * related samples (sample_qc.tsv of the run) are counted as the one sample --remove_relatives will keep,
    so a lineage that only reaches --min-samples through relatives is left out too.

Nothing is deleted: every sample stays in the VCF, the sample QC, the structure analyses and the
introductions of the next run, which keep the original regions. Only the population models see the
refined populations.

Outputs (--out PREFIX):
  PREFIX_samples.tsv       one row per sample: original and new population, action, reason. Pass it to the
                           pipeline as --refine_populations <table>; the report lists every change.
  PREFIX_populations.tsv   one row per refined population: source region, samples, coordinates
  PREFIX_pop_coords.csv    --pop_coords for the next run (original populations plus the new ones)
  PREFIX_popmap.txt        the population map the models will use (for reference; the pipeline builds it)
  PREFIX.md                what was changed and why, and the options for the next run

Example
  refine_populations.py --results results --popmap popmap.txt --pop-coords pop_coords.csv \\
      --sample-coords sample_coords.csv --out refined/refined
  nextflow run nf-demorigin ... --refine_populations refined/refined_samples.tsv \\
      --pop_coords refined/refined_pop_coords.csv --remove_relatives --pop_sets auto

Only the Python standard library is needed (Python >= 3.8).
"""
import argparse
import csv
import datetime
import glob
import math
import os
import sys
from collections import Counter, OrderedDict

VERSION = "1.26.0"
EVIDENCE_RANK = {"strong": 2, "moderate": 1}


def read_table(path):
    with open(path, newline="") as fh:
        first = fh.readline()
        fh.seek(0)
        delim = "\t" if "\t" in first else ","
        return list(csv.DictReader(fh, delimiter=delim))


def find(results, name):
    hits = sorted(glob.glob(os.path.join(results, "**", name), recursive=True))
    return hits[0] if hits else None


def read_popmap(path):
    pm = OrderedDict()
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.split()
            if len(f) >= 2 and f[1].lower() != "population":
                pm[f[0]] = f[1]
    return pm


def read_coords(path):
    out = OrderedDict()
    for r in read_table(path):
        cols = {k.lower().strip(): k for k in r}
        try:
            out[r[cols["population"]].strip()] = (float(r[cols["latitude"]]), float(r[cols["longitude"]]))
        except (KeyError, ValueError):
            continue
    return out


def read_sample_coords(path):
    out = {}
    for r in read_table(path):
        cols = {k.lower().strip(): k for k in r}
        s = cols.get("sample") or cols.get("sample_id") or list(r)[0]
        try:
            out[r[s].strip()] = (float(r[cols["latitude"]]), float(r[cols["longitude"]]))
        except (KeyError, ValueError):
            continue
    return out


def centroid(points):
    """Mean latitude and circular mean longitude (a lineage spanning the antimeridian stays in one place)."""
    lat = sum(p[0] for p in points) / len(points)
    s = sum(math.sin(math.radians(p[1])) for p in points)
    c = sum(math.cos(math.radians(p[1])) for p in points)
    return lat, math.degrees(math.atan2(s, c))


def evidence_level(text):
    t = str(text or "").lower()
    return "strong" if t.startswith("strong") else "moderate" if t.startswith("moderate") else ""


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", required=True, help="outdir of the finished run (searched for "
                    "introductions_lineages.tsv, introductions_regions.tsv and sample_qc.tsv)")
    ap.add_argument("--popmap", default=None, help="the run's popmap (sample<TAB>population); default: the "
                    "populations in the run's sample_qc.tsv (use this with the --input route)")
    ap.add_argument("--pop-coords", default=None, help="the run's --pop_coords (population,latitude,longitude); without "
                    "it the refined populations get no coordinates")
    ap.add_argument("--sample-coords", default=None, help="sample,latitude,longitude: new lineages are placed at "
                    "the centre of their specimens (otherwise at their region's coordinates)")
    ap.add_argument("--outgroup", default=None, help="popmap population of the outgroup samples (never changed)")
    ap.add_argument("--split-evidence", choices=["moderate", "strong"], default="moderate",
                    help="split a region when the sample tree gives at least this evidence for more than one "
                         "lineage (moderate: a mixed clade with >= 70%% bootstrap support; strong: >= 95%%)")
    ap.add_argument("--min-samples", type=int, default=3,
                    help="smallest population kept in the models, counted after related samples are reduced "
                         "to one (default 3, as --lineage_min_samples)")
    ap.add_argument("--no-remove-relatives", action="store_true",
                    help="count related samples individually (the next run keeps them: no --remove_relatives)")
    ap.add_argument("--drop-regions", default="", help="comma-separated regions to leave out of the models")
    ap.add_argument("--keep-regions", default="", help="comma-separated regions never to split")
    ap.add_argument("--source", default=None, help="the run to name in the .md (default: the --results folder)")
    ap.add_argument("--out", required=True, help="output prefix, e.g. refined/refined")
    ap.add_argument("--version", action="version", version=VERSION)
    a = ap.parse_args()

    lin_path = find(a.results, "introductions_lineages.tsv")
    reg_path = find(a.results, "introductions_regions.tsv")
    qc_path = find(a.results, "sample_qc.tsv")
    if not reg_path:
        sys.exit(f"no introductions_regions.tsv under {a.results}: the run needs the introductions step "
                 "(no --skip_structure / --skip_introductions)")
    qc_rows = read_table(qc_path) if qc_path else []
    if a.popmap:
        popmap = read_popmap(a.popmap)
    elif qc_rows:
        popmap = OrderedDict((r["sample"], r["population"]) for r in qc_rows if r.get("sample"))
    else:
        sys.exit("give --popmap (no sample_qc.tsv found in the results to take the populations from)")
    coords = read_coords(a.pop_coords) if a.pop_coords else OrderedDict()
    scoords = read_sample_coords(a.sample_coords) if a.sample_coords else {}
    drop = {x.strip() for x in a.drop_regions.split(",") if x.strip()}
    keep = {x.strip() for x in a.keep_regions.split(",") if x.strip()}
    regions_all = list(dict.fromkeys(p for s, p in popmap.items() if p != a.outgroup))
    for name, given in (("--drop-regions", drop), ("--keep-regions", keep)):
        bad = sorted(given - set(regions_all))
        if bad:
            sys.exit(f"{name}: not populations of the popmap: {', '.join(bad)} (have {', '.join(regions_all)})")

    # evidence per region, all SNPs and transversions only
    ev, ev_tv = {}, {}
    for r in read_table(reg_path):
        tgt = ev if r.get("snp_set") == "all" else ev_tv if r.get("snp_set") == "transversions" else None
        if tgt is not None:
            tgt[r["region"]] = r
    lineages = read_table(lin_path) if lin_path else []
    lin_of, lin_info = {}, {}
    for L in lineages:
        for s in str(L.get("samples", "")).split():
            lin_of[s] = L["lineage"]
        lin_info[L["lineage"]] = L

    # QC of the finished run: removed samples, related groups
    qc = {r["sample"]: r for r in qc_rows if r.get("sample")}
    related = {s: [x for x in str(r.get("related_group", "")).split(",") if x] for s, r in qc.items()}
    remove_rel = not a.no_remove_relatives

    # populations the introductions did not assess are the outgroup (introductions leaves out only the outgroup
    # samples): they are never changed, whatever --outgroup says
    unassessed = [p for p in regions_all if p not in ev]
    if unassessed and not a.outgroup and len(unassessed) == 1:
        a.outgroup = unassessed[0]
        print(f"{a.outgroup}: not assessed by the introductions, taken as the outgroup (never changed)")
    elif unassessed:
        sys.exit(f"populations the run's introductions did not assess: {', '.join(unassessed)}. Name the outgroup "
                 "with --outgroup; any other population missing from introductions_regions.tsv means the popmap "
                 "differs from the run's")
    regions_all = [p for p in regions_all if p != a.outgroup]

    need = EVIDENCE_RANK[a.split_evidence]
    decision = OrderedDict()   # sample -> dict
    region_note = OrderedDict()
    for reg in regions_all:
        members = [s for s, p in popmap.items() if p == reg]
        e = ev.get(reg) or {}
        lvl = evidence_level(e.get("evidence"))
        tv = evidence_level((ev_tv.get(reg) or {}).get("evidence"))
        ev_txt = (e.get("evidence") or "not assessed") + (
            f"; split support {e['split_support']}" if e.get("split_support") not in (None, "") else "")
        if reg in drop:
            region_note[reg] = f"left out of the models (--drop-regions); tree: {ev_txt}"
            for s in members:
                decision[s] = {"new": "", "action": "excluded", "reason": "region left out (--drop-regions)"}
            continue
        split = (reg not in keep and EVIDENCE_RANK.get(lvl, 0) >= need
                 and any(lin_of.get(s, "").startswith(reg + "_L") for s in members))
        if split:
            labs = sorted({lin_of[s] for s in members if s in lin_of})
            region_note[reg] = (f"split into {len(labs)} lineages ({ev_txt}"
                                + ("" if not ev_tv.get(reg) else
                                   f"; transversions only: {(ev_tv[reg].get('evidence') or 'not assessed')}")
                                + ")")
            if ev_tv.get(reg) and EVIDENCE_RANK.get(tv, 0) < need:
                region_note[reg] += (" — the transversion-only tree does not show the split as clearly, so DNA damage "
                                     "may contribute; check the sample tree")
            for s in members:
                if s in lin_of:
                    decision[s] = {"new": lin_of[s], "action": "relabelled",
                                   "reason": f"lineage {lin_of[s]} of {reg} on the sample tree"}
                else:
                    decision[s] = {"new": "", "action": "excluded",
                                   "reason": f"not on the run's sample tree (removed by its QC?), so in no lineage of {reg}"}
        else:
            why = ("--keep-regions" if reg in keep else
                   "one lineage on the sample tree" if lvl == "" else
                   f"{lvl} evidence is below --split-evidence {a.split_evidence}")
            region_note[reg] = f"kept as one population ({why}; tree: {ev_txt})"
            for s in members:
                decision[s] = {"new": reg, "action": "unchanged", "reason": ""}
    for s, p in popmap.items():
        if p == a.outgroup:
            decision[s] = {"new": p, "action": "unchanged", "reason": "outgroup"}

    # samples the finished run's QC removed stay removed (the next QC decides again)
    for s, d in decision.items():
        q = qc.get(s) or {}
        d["run_qc"] = q.get("status", "")
        if q.get("status") == "removed" and d["action"] != "excluded" and not str(q.get("reason", "")).startswith("related"):
            d["note"] = f"removed by the run's QC ({q.get('reason', '')}); the next QC decides again"

    # population sizes, counting each group of relatives once when --remove_relatives will be used
    def unrelated_count(samples):
        ss = [s for s in samples if not ((qc.get(s) or {}).get("status") == "removed"
                                         and not str((qc.get(s) or {}).get("reason", "")).startswith("related"))]
        if not remove_rel:
            return len(ss)
        seen, n = set(), 0
        for s in ss:
            if s in seen:
                continue
            grp = {s} | set(related.get(s, []))
            seen |= grp
            n += 1
        return n

    pops = OrderedDict()
    for s, d in decision.items():
        if d["new"] and d["new"] != a.outgroup:
            pops.setdefault(d["new"], []).append(s)
    small = {}
    for p, ss in pops.items():
        n_u = unrelated_count(ss)
        if n_u < a.min_samples:
            small[p] = n_u
    for s, d in decision.items():
        if d["new"] in small:
            n_u = small[d["new"]]
            n_all = len(pops[d["new"]])
            d["reason"] = (f"{d['new']} has {n_all} sample(s)"
                           + (f", {n_u} once relatives are reduced to one" if n_u != n_all else "")
                           + f" (< --min-samples {a.min_samples}): too few for a population spectrum")
            d["lineage"] = d["new"]
            d["new"], d["action"] = "", "excluded"
    pops = OrderedDict((p, ss) for p, ss in pops.items() if p not in small)
    for reg in region_note:
        members = [s for s, p in popmap.items() if p == reg]
        kept = sorted({decision[s]["new"] for s in members if decision[s]["new"]})
        if reg not in drop and members and not kept:
            region_note[reg] += (f"; every one of them is smaller than --min-samples {a.min_samples}, so {reg} is left "
                                 "out of the models")
        elif reg not in drop and len(kept) < len({decision[s].get("lineage") or decision[s]["new"] for s in members}):
            region_note[reg] += f"; in the models: {', '.join(kept)}"

    # coordinates
    pop_rows, out_coords = [], OrderedDict(coords)
    for p, ss in pops.items():
        reg = popmap[ss[0]]
        if p in coords:
            lat, lon, how = *coords[p], "--pop-coords"
        elif p == reg and reg not in ev:
            # an unchanged population the introductions did not assess and without coordinates: the outgroup
            # when --outgroup was not given. Kept as it is; it needs no coordinates.
            pop_rows.append({"population": p, "region": reg, "n_samples": len(ss), "n_after_relatives": len(ss),
                             "latitude": "", "longitude": "", "coordinates": "none (not in --pop-coords)",
                             "samples": " ".join(ss),
                             "warning": "not assessed by the introductions; the outgroup? (give --outgroup)"})
            continue
        else:
            pts = [scoords[s] for s in ss if s in scoords]
            if pts and len(pts) == len(ss):
                (lat, lon), how = centroid(pts), "centre of its specimens (--sample-coords)"
            elif not a.pop_coords:
                lat = lon = ""
                how = "none (the run has no coordinates)"
            elif reg in coords:
                lat, lon = coords[reg]
                how = f"coordinates of region {reg} (give --sample-coords to place lineages apart)"
            else:
                sys.exit(f"no coordinates for {p} or its region {reg} in --pop-coords")
            if lat != "":
                out_coords[p] = (lat, lon)
        L = lin_info.get(p, {})
        warn = ""
        n_u = unrelated_count(ss)
        if n_u < 4:
            warn = f"{n_u} unrelated samples: the spectrum is small; expect wide intervals"
        pop_rows.append({"population": p, "region": reg, "n_samples": len(ss), "n_after_relatives": n_u,
                         "lineage_source": L.get("source", ""), "oldest_year": L.get("oldest_year", ""),
                         "latitude": "" if lat == "" else round(lat, 4), "longitude": "" if lon == "" else round(lon, 4), "coordinates": how,
                         "samples": " ".join(ss), "warning": warn})
    shared = Counter((r["latitude"], r["longitude"]) for r in pop_rows if r["latitude"] != "")
    for r in pop_rows:
        if r["latitude"] != "" and shared[(r["latitude"], r["longitude"])] > 1:
            r["warning"] = "; ".join(x for x in (r["warning"], "same coordinates as another population: psi/TDOA "
                                                 "cannot separate them in space") if x)

    # ---- write
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    cols = ["sample", "original_population", "new_population", "action", "reason", "lineage",
            "region_evidence", "run_qc_status", "related_to", "note"]
    with open(a.out + "_samples.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        for s, d in decision.items():
            reg = popmap[s]
            w.writerow({"sample": s, "original_population": reg, "new_population": d["new"],
                        "action": d["action"], "reason": d["reason"],
                        "lineage": d.get("lineage") or lin_of.get(s, ""),
                        "region_evidence": (ev.get(reg) or {}).get("evidence", ""),
                        "run_qc_status": d.get("run_qc", ""), "related_to": ",".join(related.get(s, [])),
                        "note": d.get("note", "")})
    pcols = ["population", "region", "n_samples", "n_after_relatives", "lineage_source", "oldest_year",
             "latitude", "longitude", "coordinates", "samples", "warning"]
    with open(a.out + "_populations.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=pcols, delimiter="\t")
        w.writeheader()
        w.writerows(pop_rows)
    with open(a.out + "_pop_coords.csv", "w") as fh:
        fh.write("population,latitude,longitude\n")
        for p, (la, lo) in out_coords.items():
            fh.write(f"{p},{la:.6g},{lo:.6g}\n")
    with open(a.out + "_popmap.txt", "w") as fh:
        for s, d in decision.items():
            if d["new"]:
                fh.write(f"{s}\t{d['new']}\n")

    moved = [(s, d) for s, d in decision.items() if d["action"] == "relabelled"]
    excl = [(s, d) for s, d in decision.items() if d["action"] == "excluded"]
    model_pops = [p for p in pops if p != a.outgroup]
    md = [f"# Population refinement — {datetime.date.today().isoformat()}", "",
          f"From the run in `{a.source or os.path.abspath(a.results)}` (refine_populations.py {VERSION}; "
          f"split at {a.split_evidence} evidence or more; smallest population {a.min_samples} samples"
          + ("" if a.no_remove_relatives else ", relatives counted once") + ").", "",
          "These changes apply to the population models only (GADMA, ψ/TDOA, the diversity cline). Every sample "
          "stays in the VCF, the sample QC, the structure analyses and the introductions, under its original "
          "region.", "", "## Regions", ""]
    md += [f"- **{reg}**: {note}" for reg, note in region_note.items()]
    md += ["", f"## Populations of the models ({len(model_pops)})", "",
           "| population | from | samples | after relatives | coordinates | warning |", "|---|---|---|---|---|---|"]
    md += [f"| {r['population']} | {r['region']} | {r['samples']} | {r['n_after_relatives']} | " +
           (f"{r['latitude']}, {r['longitude']} ({r['coordinates']})" if r["latitude"] != "" else r["coordinates"])
           + f" | {r['warning']} |" for r in pop_rows]
    md += ["", f"## Samples placed in new populations ({len(moved)})", ""]
    md += [f"- {s}: {popmap[s]} → **{d['new']}**" for s, d in moved] or ["- none"]
    md += ["", f"## Samples left out of the models ({len(excl)})", ""]
    md += [f"- {s} ({popmap[s]}): {d['reason']}" for s, d in excl] or ["- none"]
    rel_note = [f"- {s} ({popmap[s]}): related to {', '.join(g)}" for s, g in related.items() if g]
    if rel_note:
        md += ["", "## Related samples in the run's QC", "",
               ("With `--remove_relatives` the next run keeps one sample of each group (the one with the least "
                "missing data):" if remove_rel else "Kept (--no-remove-relatives):")] + rel_note
    md += ["", "## Next run", "", "```",
           f"--refine_populations {a.out}_samples.tsv \\",
           f"--pop_coords {a.out}_pop_coords.csv \\",
           ("--remove_relatives \\" if remove_rel else "") + "",
           "--pop_sets auto            # the population names changed: sets naming old populations fail",
           "```", "",
           "If `--origin_pops` was set, rewrite it with the new names. The report of the next run lists these "
           "changes in its summary and in `report/population_refinement.tsv`."]
    with open(a.out + ".md", "w") as fh:
        fh.write("\n".join(md) + "\n")

    print(f"{len(model_pops)} populations for the models: {', '.join(model_pops)}")
    print(f"{len(moved)} sample(s) relabelled, {len(excl)} left out of the models")
    for reg, note in region_note.items():
        print(f"  {reg}: {note}")
    print(f"wrote {a.out}_samples.tsv, {a.out}_populations.tsv, {a.out}_pop_coords.csv, {a.out}_popmap.txt, {a.out}.md")


if __name__ == "__main__":
    main()
