#!/usr/bin/env python3
"""
make_report.py — combine GADMA topology comparisons with psi/TDOA and
diversity-cline origin estimates into figures and a self-contained HTML report.

Outputs (in --outdir):
  tree_check.tsv                 which tree each set's spectrum supports before any fit (tree_check.py)
  haplotype_*.tsv, diyabc_*.tsv  tables of the haplotype checks and of DIYABC Random Forest, when they ran
  topology_ranking.tsv           every GADMA run, ranked within each population set
  origin_estimates.tsv           origin point from each line of evidence
  figures/*.png|pdf              static figures
  demorigin_report.html          interactive report (Leaflet map + embedded figures)
"""
import argparse
import base64
import csv
import glob
import html
import json
import math
import os
import shutil
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
from demorigin_tools import lon_arc  # noqa: E402  (shortest longitude arc; shared with the origin grid)
import structure_io as sio  # noqa: E402
import summarize_gadma as sg  # noqa: E402  (shared trace drawing)
import gadma_ci as gci  # noqa: E402  (CI loading incl. refits)
import trio_consistency as tcons  # noqa: E402

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker  # noqa: E402

from demorigin_version import VERSION  # noqa: E402,F401  (single source of the version)
INK = "#1f2933"
MUTED = "#7b8794"
ACCENT = "#c2410c"
SEQ = "magma_r"


# --------------------------------------------------------------------------- #

# Leaflet tile template: its {s}/{z}/{x}/{y}/{r} are filled by Leaflet in the browser (kept out of f-strings)
TILE_URL = "https://{s}.basemaps.cartocdn.com/light_all/{z}/{x}/{y}{r}.png"

def read_tsv(path):
    if not path or not os.path.exists(path):
        return []
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_coords(path):
    out = {}
    with open(path) as fh:
        r = csv.DictReader(fh)
        cols = {c.lower(): c for c in r.fieldnames}
        for row in r:
            out[row[cols["population"]].strip()] = (float(row[cols["latitude"]]), float(row[cols["longitude"]]))
    return out


def load_json(path):
    if path and os.path.exists(path):
        with open(path) as fh:
            return json.load(fh)
    return None


def b64(fig_path):
    with open(fig_path, "rb") as fh:
        return "data:image/png;base64," + base64.b64encode(fh.read()).decode()


def save(fig, outdir, name):
    os.makedirs(os.path.join(outdir, "figures"), exist_ok=True)
    png = os.path.join(outdir, "figures", name + ".png")
    fig.savefig(png, dpi=200, bbox_inches="tight")
    fig.savefig(os.path.join(outdir, "figures", name + ".pdf"), bbox_inches="tight")
    plt.close(fig)
    return png


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(colors=INK, labelsize=8)
    ax.xaxis.label.set_color(INK)
    ax.yaxis.label.set_color(INK)


# Maps: populations spanning the antimeridian (e.g. Fiji at 178 E with the Americas) are drawn on one continuous
# frame centred on PLOT_C (0 unless their shortest longitude arc crosses 180). px() gives a longitude in that
# frame (relative to PLOT_C, in [-180, 180)); with PLOT_C = 0 it changes nothing.
PLOT_C = 0.0


def set_plot_frame(lons):
    global PLOT_C
    west, east = lon_arc(lons)
    PLOT_C = ((west + east) / 2 + 180.0) % 360.0 - 180.0 if east > 180.0 else 0.0
    return PLOT_C


def px(lon):
    if PLOT_C == 0.0:
        return lon
    r = (np.asarray(lon, float) - PLOT_C + 180.0) % 360.0 - 180.0
    return float(r) if np.ndim(r) == 0 else r


def lon_mean(lons):
    """Circular mean of longitudes (an ancestor of Fiji and Mexico sits in the Pacific, not in Africa)."""
    r = np.radians(np.asarray(lons, float))
    return float(math.degrees(math.atan2(np.sin(r).mean(), np.cos(r).mean())))


def haversine(lat1, lon1, lat2, lon2):
    lat1, lon1, lat2, lon2 = map(math.radians, (lat1, lon1, lat2, lon2))
    h = math.sin((lat2 - lat1) / 2) ** 2 + math.cos(lat1) * math.cos(lat2) * math.sin((lon2 - lon1) / 2) ** 2
    return 2 * 6371.0088 * math.asin(math.sqrt(min(1, max(0, h))))


# --------------------------------------------------------------------------- #
def gadma_loglik(run):
    """GADMA's log-likelihood of the reported model (summaries before 1.26 don't say which model that is)."""
    for k in ("model_loglik", "aic_model_loglik", "logLL_model_loglik"):
        if run.get(k) is not None:
            return run[k]
    return None


def load_tree_checks(tree_dir):
    """(rows of every *.tree_check.tsv, {set_id: summary}) written by tree_check.py; empty without a folder."""
    if not tree_dir:
        return [], {}
    sums = {}
    for f in sorted(glob.glob(os.path.join(tree_dir, "**", "*.tree_check.json"), recursive=True)):
        s_ = load_json(f)
        if s_ and s_.get("set_id"):
            sums[s_["set_id"]] = s_
    rows = []
    for f in sorted(glob.glob(os.path.join(tree_dir, "**", "*.tree_check.tsv"), recursive=True)):
        rows += read_tsv(f)
    return rows, sums


def table(title, rows, cols, limit=25):
    """An HTML table card of rows (dicts) with the given columns, numbers to four significant figures."""
    if not rows:
        return ""
    def fmt(v):
        if v is None:
            return ""
        try:
            return f"{float(v):.4g}"
        except (TypeError, ValueError):
            return str(v)
    body = "".join("<tr>" + "".join(f"<td>{html.escape(fmt(r.get(c, '')))}</td>" for c in cols) + "</tr>"
                   for r in rows[:limit])
    more = f"<p class=\"sub\">Showing {min(limit, len(rows))} of {len(rows)} rows; all rows are in the Excel workbook.</p>" if len(rows) > limit else ""
    return (f"<h3>{html.escape(title)}</h3><div class=\"card scroll\"><table><thead><tr>"
            + "".join(f"<th>{c}</th>" for c in cols) + f"</tr></thead><tbody>{body}</tbody></table></div>{more}")


def load_findings(folder, name, outdir):
    """A step that words its own findings (haplotype_checks.py, diyabc_summary.py): its JSON, its tables by name
    (also copied to outdir, where the workbook reads them) and its figure. Empty without a folder."""
    res = {"findings": [], "tables": {}, "figure": None}
    if not folder:
        return res
    js = glob.glob(os.path.join(folder, "**", name), recursive=True)
    res.update((load_json(js[0]) if js else None) or {})
    for f in sorted(glob.glob(os.path.join(folder, "**", "*.tsv"), recursive=True)):
        rows = read_tsv(f)
        res["tables"][os.path.basename(f)[:-4]] = rows
        write_tsv(os.path.join(outdir, os.path.basename(f)), rows)
    png = glob.glob(os.path.join(folder, "**", name.replace(".json", ".png")), recursive=True)
    if png:
        os.makedirs(os.path.join(outdir, "figures"), exist_ok=True)
        res["figure"] = shutil.copy(png[0], os.path.join(outdir, "figures", os.path.basename(png[0])))
    return res


def figure_html(path, caption):
    return (f'<figure><img src="{b64(path)}" alt="{html.escape(caption)}"><figcaption>{html.escape(caption)}</figcaption></figure>'
            if path else "")


def diyabc_html(d, prefix="diyabc"):
    if not d["tables"].get(prefix + "_groups"):
        return ""
    n = d.get("simulations")
    title = ("Origin" if prefix.endswith("origin") else "Histories you gave" if d.get("custom") else "Order of branching and number of arrivals")
    meaning = ("Every claim groups histories that pass through places nobody sampled with histories that do not. "
               if d.get("question") == "route" else
               "The regions are taken to descend from one ancestor nobody sampled: did it come from the source, the source from it, or both from "
               "elsewhere? " if d.get("question") == "origin" else "")
    out = (f"<h2>{title} (DIYABC Random Forest)</h2><p class=\"sub\">{meaning}"
           + (f"{n:,} data sets were simulated per run under {d.get('histories')} histories, equally many for each claim, and a random "
              f"forest of {d.get('trees')} trees voted on which of them the data resemble. " if n else "")
           + "<i>probability</i>: that the winner is right. <i>recognised_pct</i>: how often simulations of a claim are recognised as such. "
             "<i>as_low_if_true_pct</i>: share of a claim's own simulations that got as few votes as the data gives it; near 0 rules the "
             "claim out.</p>")
    out += figure_html(d["figure"], "Top: votes per claim in each run. Bottom: the simulated data sets (one dot each) and the real data (star) on "
                                    "the two main axes of the summary statistics; the star should lie among the dots.")
    for name, title in ((prefix + "_groups", "Votes per claim"), (prefix + "_histories", "Votes per history"),
                        (prefix + "_runs", "The runs, and whether their simulations can reproduce the data")):
        rows = d["tables"].get(name) or []
        if rows:
            out += table(title, rows, list(rows[0]), 60)
    return out


def haplotype_html(d):
    if not d["tables"]:
        return ""
    out = ("<h2>Haplotype checks: crashes and founding events</h2><p class=\"sub\">Few founders leave descendants with long identical "
           "stretches of genome, within a specimen and between specimens; recombination and mutation shorten them every generation. No "
           "demographic model is used, so this checks the models. <i>age_vs</i> comparisons assume the same recombination and mutation rate "
           "everywhere.</p>")
    out += figure_html(d["figure"], "Left: share of each specimen's genome in long identical stretches. Middle: share of the genome that pairs of "
                                    "specimens have in common in long stretches. Right: how fast linkage between SNPs fades with distance.")
    lengths = d.get("length_columns") or ["pct_gt10kb", "pct_gt20kb", "pct_gt50kb", "pct_gt100kb"]
    pops = [{"population": p, "specimens": v.get("specimens"), "het_vs_baseline_pct": v.get("het_vs_baseline_pct"),
             lengths[1]: v.get(lengths[1]), lengths[3]: v.get(lengths[3]), "crash": "yes" if v.get("crash") else "no",
             "age_vs_" + str(d.get("reference")): v.get("age_vs_reference"), "generations": v.get("generations"),
             "generations_max": v.get("generations_max")} for p, v in (d.get("populations") or {}).items()]
    pops = [{k: (f"{x:.3g}" if isinstance(x, float) else x) for k, x in r.items()} for r in pops]
    if pops:
        out += table("Per population (medians of unflagged diploid specimens; generations need --recombination_rate)", pops,
                     [k for k in pops[0] if any(r[k] not in (None, "") for r in pops)], 40)
    for name, title in (("haplotype_population_pairs", "Sharing between populations (% of the genome in shared stretches; median of pairs)"),
                        ("haplotype_specimens", "Per specimen")):
        rows = d["tables"].get(name) or []
        if rows:
            out += table(title, rows, list(rows[0]), 90)
    return out


def tree_check_notes(checks, summaries, best, status):
    """[(text, kind)] comparing the tree read from each spectrum (tree_check.py) with the trees GADMA fitted.

    The check needs no fitted model, so it is reported also for sets whose GADMA fits are not interpreted;
    the comparison with GADMA's best tree is made only for interpreted sets."""
    notes = []
    pct = lambda v: "?" if v is None else f"{float(v):.0%}"   # noqa: E731
    for sid, t in checks.items():
        st, pair = t.get("status"), t.get("closest_pair") or []
        fitted = {r["ancestral_lineage"] for r in summaries if r.get("set_id") == sid and r.get("ancestral_lineage")}
        if st == "clear":
            txt = (f"{sid}: tree check (from the spectrum, before any fit): {t['first']} splits off first, "
                   f"{' and '.join(pair)} are closest, in {pct(t.get('support'))} of {t.get('n_bootstrap')} bootstrap "
                   "spectra")
            gadma_first = best[sid]["ancestral_lineage"] if sid in best and not (status or {}).get(sid) else None
            if fitted and t["first"] not in fitted:
                notes.append((txt + f". GADMA was given only the tree in which {' or '.join(sorted(fitted))} splits off "
                              "first, which this does NOT support: refit with --topologies supported (or all) before "
                              "reading its times and sizes.", "caveat"))
            elif len(fitted) == 1:
                notes.append((txt + ". GADMA was given only this tree, so its likelihood was not used to choose it: "
                              "say so when reporting it.", "answer"))
            elif gadma_first and gadma_first != t["first"]:
                notes.append((txt + f". GADMA's best fit has {gadma_first} splitting off first: they DISAGREE. The check "
                              "makes no assumption about sizes or migration, so look first at that fit's convergence "
                              "and at migration rates near their upper bound, which can stand in for a wrong tree.",
                              "caveat"))
            elif gadma_first:
                notes.append((txt + "; GADMA's best fit has the same tree.", "answer"))
            else:
                notes.append((txt + ".", "answer"))
        elif st in ("unclear", "conflict", "no bootstrap", "no data"):
            notes.append((f"{sid}: the tree check cannot decide which population splits off first: "
                          f"{t.get('note') or st}. Fit every tree (--topologies all) and let GADMA compare them.",
                          "caveat"))
        z = t.get("f4_first_z")
        if st == "clear" and z is not None and abs(float(z)) > 3:
            more = pair[0] if float(t["f4_first"]) > 0 else pair[1]
            notes.append((f"{sid}: {t['first']} shares more derived alleles with {more} than with "
                          f"{pair[1] if more == pair[0] else pair[0]} (f4 z = {abs(float(z)):.1f}). In this tree both should "
                          "share equally, so this points to gene flow after the splits.", "note"))
        if st == "clear" and t.get("barely_distinct"):
            notes.append((f"{sid}: {' and '.join(pair)} are barely distinct (Fst {float(t['fst_closest']):.3f}). The time "
                          "of the split between them is hard to estimate; consider a run with the two merged into one "
                          "population.", "note"))
    return notes


def rank_topologies(summaries, cis=None):
    """Rank every fit (topology x model structure x migration) within each population set.

    Criterion, in order of preference:
      CLAIC from GADMA_CI (Godambe; valid for linked SNPs, penalises extra parameters), if every fit converged,
      GADMA's own AIC (unlinked SNPs; its CLAIC is not used: the penalty means nothing away from an optimum),
      then log-likelihood when all fits share a model, or AIC from the log-likelihood and the parameter count.
    Differences are read like AIC: > 10 strong, 4-10 moderate, < 4 not distinguishable."""
    cis = cis or {}
    by_set = {}
    for s_ in summaries:
        by_set.setdefault(s_["set_id"], []).append(s_)
    rows, best = [], {}
    for sid, runs in by_set.items():
        def ci_of(r):
            return cis.get(r.get("run_id") or f"{r['set_id']}__{r['order_id']}") or {}

        def loglik(r):
            # a recomputed value on the folded spectrum (fitted misid of unknown value) is not GADMA's likelihood
            v = None if (r.get("ancestral_misid") and r.get("p_misid") is None) else r.get("loglik_recomputed")
            return gadma_loglik(r) if v is None else v

        def n_par(r):
            c = ci_of(r)
            return None if c.get("n_parameters") is None else c["n_parameters"] + len(c.get("dropped") or [])
        n_models = len({r.get("model_id", "default") for r in runs})
        # CLAIC only when every fit converged (its penalty is meaningless away from an optimum)
        if all(ci_of(r).get("claic_valid", ci_of(r).get("claic") is not None and
                             ci_of(r).get("convergence", {}).get("converged", False)) for r in runs):
            crit, score = "CLAIC (Godambe)", (lambda r: ci_of(r)["claic"])
        elif all(r.get("aic_model_score") is not None for r in runs):
            some_ci = any(ci_of(r) for r in runs)
            crit = "GADMA AIC" + (" (CLAIC not used: not all fits converged)" if some_ci else "")
            score = (lambda r: r["aic_model_score"])
        elif n_models == 1:
            crit, score = "logL (uncorrected for linkage)", (lambda r: -(loglik(r) if loglik(r) is not None else -1e300))
        elif all(n_par(r) is not None and loglik(r) is not None for r in runs):
            crit = "AIC from logL (uncorrected for linkage; CLAIC not used: not all fits converged)"
            score = (lambda r: 2.0 * n_par(r) - 2.0 * loglik(r))
        else:
            crit, score = "none available", (lambda r: 0.0)
        runs.sort(key=score)
        top = score(runs[0])
        for i, r in enumerate(runs):
            c = ci_of(r)
            conv = c.get("convergence", {}).get("converged") if c else None
            rc = r.get("repeat_convergence")
            reasons = run_status(r, c)
            n_est = c.get("n_parameters") if c else None
            rows.append({
                "set_id": sid, "rank": i + 1, "run_id": r.get("run_id"), "order_id": r["order_id"],
                "model_id": r.get("model_id", "default"), "final_structure": r.get("final_structure"),
                "migration": "no" if r.get("no_migrations") else "yes",
                "population_order": ">".join(r["population_order"]),
                "ancestral_lineage": r["ancestral_lineage"],
                "newick": r.get("newick", "NA"),
                "criterion": crit,
                "score": score(r) if crit != "none available" else None,
                "delta_score": (score(r) - top) if crit != "none available" else None,
                # CLAIC only where it is valid (a converged fit with a positive Godambe penalty); away from an
                # optimum the penalty tr(J H^-1) can be any size or sign, so the value is not shown
                "claic": c.get("claic") if c and c.get("claic_valid") else None,
                "claic_penalty": c.get("claic_penalty") if c else None,
                "claic_valid": "" if not c else ("yes" if c.get("claic_valid") else "no"),
                "gadma_loglik": gadma_loglik(r), "model_chosen_by": r.get("model_chosen_by"),
                "gadma_score": r.get("aic_model_score", r.get("claic_model_score", r.get("logLL_model_score"))),
                # parameters of the model, and those the Godambe step could estimate (a parameter at a
                # constraint is dropped from the second count; it is not a smaller model)
                "n_parameters": (n_est + len(c.get("dropped") or [])) if n_est is not None else None,
                "n_parameters_estimable": n_est,
                # why fits of one structure differ in parameter count: GADMA picks each epoch's size dynamics
                # (constant: 1 size; linear / exponential: 2), and a migration rate estimated as 0 is not in
                # the exported model at all
                "model_shape": model_shape(r),
                "converged": "" if conv is None else ("yes" if conv else "NO"),
                "repeats_at_best": f"{rc.get('n_at_best', rc.get('n_within_1pct'))}/{rc['n_repeats']}" if rc else "",
                "repeats_agree": "" if not (rc and rc.get("n_repeats")) else
                                 ("yes" if not any(x.startswith("only") or x.startswith("a single") for x in reasons)
                                  else "NO"),
                "status": "ok" if not reasons else "NOT INTERPRETED: " + "; ".join(reasons),
                "error": r.get("error", r.get("loglik_recompute_error", "")),
            })
        best[sid] = runs[0]
    return rows, best


def model_shape(run):
    """Size dynamics of every epoch and the migration rates of a fit, e.g.
    'ancestral constant; P0 linear+linear; P1 constant | 2 migration rates'."""
    demes_ = run.get("demes") or []
    if not demes_:
        return ""
    parts = []
    for d in demes_:
        fns = [ep.get("size_function", "constant") for ep in d.get("epochs") or []]
        parts.append(f"{d['name']} {'+'.join(fns) if fns else '?'}")
    mig = [m for m in run.get("migrations") or [] if (m.get("rate") or 0) > 0]
    pul = [m for m in run.get("migrations") or [] if m.get("pulse_proportion")]
    return "; ".join(parts) + f" | {len(mig)} migration rate(s)" + (f", {len(pul)} pulse(s)" if pul else "")


# A fit is interpreted only once its optimum is reproduced: at least this many independent GADMA repeats
# reach the best log-likelihood. Set from --min-repeats-agree. (A count, not a share: the GADMA module adds
# batches of repeats until it is met, and a share would rise with every batch.)
MIN_REPEATS_AGREE = 3


def repeats_needed(n):
    """Repeats that must reach the best log-likelihood (n repeats were run)."""
    return MIN_REPEATS_AGREE


def run_status(run, c=None):
    """Why a GADMA fit cannot be interpreted yet; [] when it can.

    * the optimum is not reproduced: fewer than --min-repeats-agree repeats reach the best log-likelihood
      (within the tolerance of summarize_gadma), or GADMA ran a single repeat, which cannot show it;
    * the Godambe check says the reported best model is not at a likelihood optimum, and no re-optimisation
      reached one (a refit whose CIs are Godambe at the re-optimised point counts as converged)."""
    reasons = []
    rc = run.get("repeat_convergence") or {}
    n = rc.get("n_repeats") or 0
    k = rc.get("n_at_best", rc.get("n_within_1pct")) or 0
    if n == 1:
        reasons.append("a single GADMA repeat cannot show that the optimum is reproducible")
    elif n:
        need = repeats_needed(n)
        if k < need:
            reasons.append(f"only {k} of {n} GADMA repeats reach the best log-likelihood (need {need})")
    conv = ((c or {}).get("convergence") or {}).get("converged")
    method = str(((c or {}).get("refit") or {}).get("method", ""))
    if conv is False and not method.startswith("Godambe"):
        reasons.append("the best model is not at a likelihood optimum (Godambe check)")
    return reasons


def set_status(rank_rows):
    """{set_id: [reasons]} — a set is interpreted only when its best fit is at a reproduced optimum and every
    alternative it is compared with is reproduced too (an alternative stuck below its optimum makes the
    difference look larger than it is)."""
    out, alts = {}, {}
    for r in rank_rows:
        sid = r["set_id"]
        out.setdefault(sid, [])
        st = r.get("status", "ok")
        if st == "ok":
            continue
        why = st.split(": ", 1)[-1]
        if r["rank"] == 1:
            out[sid].append(f"best fit: {why}")
        elif "repeats" in why:
            alts.setdefault(sid, []).append(f"{r.get('newick', '').rstrip(';')} [{r.get('model_id', '')}]")
    for sid, al in alts.items():
        out[sid].append(f"{len(al)} alternative fit(s) not reproduced by the repeats either: {', '.join(al)}")
    return out


def crit_short(c):
    return "CLAIC" if c.startswith("CLAIC") else "AIC" if c.startswith(("GADMA", "AIC")) else "logL" if c.startswith("logL") else ""


def support(d):
    return "strong" if d > 10 else "moderate" if d > 4 else "not distinguishable"


support_level = support   # the ungated reading, for model_tests' per-set wrapper


FOUNDER_GROWTH = 1.5   # later / founding size needed to call a small founding size a founder event


FOUNDER_BOUND_HI, FOUNDER_BOUND_LO = 99.0, 0.0105   # founding size / source at GADMA's size bounds (100, 0.01)


def model_tests(rank_rows, summaries, status=None, cis=None):
    """Structured comparisons within each set, holding the topology fixed at the best one:
    each alternative structure / migration setting vs the best fit, plus whether the
    preferred topology is the same under every model.

    status ({set_id: [reasons]}, from set_status): a set with reasons is not interpreted, so its
    support_for_best reads 'unresolved' instead of a strength.
    cis ({run_id: CI dict}): founder rows take the adjusted likelihood-ratio test of GADMA_CI_REFIT
    (refit 'founder_tests'), which compares the fit with one holding the population at one size since the split."""
    status = status or {}
    cis = cis or {}
    out = []
    by_set = {}
    for r in rank_rows:
        by_set.setdefault(r["set_id"], []).append(r)
    summ = {s_.get("run_id"): s_ for s_ in summaries}
    for sid, rows in by_set.items():
        if rows[0]["delta_score"] is None:
            continue
        unresolved = bool(status.get(sid))
        def support(d, _u=unresolved):   # noqa: E306  (gated strength for this set)
            return "unresolved (fits not converged / repeats disagree)" if _u else support_level(d)
        b = rows[0]
        same_topo = [r for r in rows if r["order_id"] == b["order_id"]]
        def complexity(r):
            # fitted parameter count first; structure (epochs, migration on/off) breaks ties
            st = sum(int(x) for x in str(r.get("final_structure") or "0").split(",") if x.isdigit())
            return (r["n_parameters"] if r.get("n_parameters") is not None else 0,
                    st * 3 + (0 if r.get("migration") == "no" else 2))
        for r in same_topo[1:]:
            kind = ("size-change test" if r["final_structure"] != b["final_structure"] and r["migration"] == b["migration"]
                    else "migration test" if r["migration"] != b["migration"] and r["final_structure"] == b["final_structure"]
                    else "model test")
            simpler = b if complexity(b) <= complexity(r) else r
            out.append({"set_id": sid, "test": kind, "topology": b["newick"],
                        "best_model": b["model_id"], "alternative": r["model_id"],
                        "delta": r["delta_score"], "support_for_best": support(r["delta_score"]),
                        "simpler_model": simpler["model_id"]})
        # topology robustness: best topology under each model
        for mid in dict.fromkeys(r["model_id"] for r in rows):
            sub = [r for r in rows if r["model_id"] == mid]
            if len(sub) > 1:
                out.append({"set_id": sid, "test": "topology_under_model", "topology": sub[0]["newick"],
                            "best_model": mid, "alternative": sub[1]["newick"],
                            "delta": sub[1]["delta_score"] - sub[0]["delta_score"],
                            "support_for_best": support(sub[1]["delta_score"] - sub[0]["delta_score"])})
        # founder events in the best fit. A founding size is a parameter value; whether the data need the size
        # change comes from the founder test (adjusted LRT against a constant-size fit, GADMA_CI_REFIT)
        sb = summ.get(b["run_id"]) or {}
        has_size_test = any(t["set_id"] == sid and t["test"] == "size-change test" for t in out)
        ftests = {f["deme"]: f for f in ((cis.get(b["run_id"]) or {}).get("refit") or {}).get("founder_tests") or []}
        for sp in sb.get("splits", []):
            if sp.get("founder_ratio") is not None and sp["child"] in sb.get("population_order", []) + [
                    d["name"] for d in sb.get("demes", []) if not d["extant"]]:
                gr = sp.get("growth_after_founding")
                fr = sp["founder_ratio"]
                bound = ("founding size at the upper size bound" if fr >= FOUNDER_BOUND_HI else
                         "founding size at the lower size bound" if fr <= FOUNDER_BOUND_LO else "")
                out.append({"set_id": sid, "test": "founder", "topology": b["newick"], "best_model": b["model_id"],
                            "alternative": f"{sp['child']} from " + ",".join(
                                x if x in sb.get("population_order", []) else f"ancestral deme {x}"
                                for x in sp["ancestors"]),
                            "delta": fr, "growth_after_founding": gr,
                            # present size / source size: identified even where the founding size and the
                            # growth trade off along a ridge
                            "present_vs_source": fr * gr if gr is not None else None,
                            # founding small and growing at least 1.5-fold afterwards (None: older summaries)
                            "grew": None if gr is None else gr >= FOUNDER_GROWTH,
                            "at_bound": bound,
                            "lrt_D_adjusted": (ftests.get(sp["child"]) or {}).get("D_adjusted"),
                            "lrt_p": (ftests.get(sp["child"]) or {}).get("p_value"),
                            "support_for_best": founder_support(ftests.get(sp["child"]), unresolved, has_size_test,
                                                                gr)})
    return out


def founder_support(ft, unresolved, has_size_test, growth):
    """support_for_best of a founder row."""
    if unresolved:
        return "unresolved (fits not converged / repeats disagree)"
    if ft and ft.get("p_value") is not None:
        p = ft["p_value"]
        return (f"size change supported (adjusted LRT p = {p:.2g})" if p < 0.05 else
                f"not supported (adjusted LRT p = {p:.2g}): one size since the split fits as well")
    if ft and ft.get("error"):
        return f"test failed: {ft['error']}"
    if growth is not None and abs(growth - 1) < 1e-6:
        return "no size change in this model (constant size after the split)"
    if has_size_test:
        return "see the size-change test"
    return "untested: run the CI refit step (--ci_refit) for the founder test"


def place_demes(run, coords, origin):
    """Assign map coordinates to every deme of a GADMA graph.
    extant -> sampled coordinates; root -> origin estimate (if any) else
    centroid of descendants; other ancestors -> centroid of extant descendants."""
    demes = {d["name"]: d for d in run.get("demes", [])}
    kids = {n: [] for n in demes}
    for n, d in demes.items():
        for a in d["ancestors"]:
            kids.setdefault(a, []).append(n)

    def leaves(n):
        if demes[n]["extant"] and n in coords:
            return [n] + [l for k in kids.get(n, []) for l in leaves(k)]
        return [l for k in kids.get(n, []) for l in leaves(k)]

    loc = {}
    for n, d in demes.items():
        if d["extant"] and n in coords:
            loc[n] = coords[n]
        else:
            ls = leaves(n)
            if not d["ancestors"] and origin is not None:
                loc[n] = origin
            elif ls:
                loc[n] = (float(np.mean([coords[l][0] for l in ls])), lon_mean([coords[l][1] for l in ls]))
    return loc


# --------------------------------------------------------------------------- #
def fig_psi_surface(grid, boots, coords, origin, div_origin, outdir, located=True):
    if not grid:
        return None
    la = np.array([float(r["latitude"]) for r in grid])
    lo = np.round(px(np.array([float(r["longitude"]) for r in grid])), 6)
    z = np.log10(np.array([float(r["rel_ssr"]) for r in grid]))
    ul, uo = np.unique(la), np.unique(lo)
    Z = np.full((len(ul), len(uo)), np.nan)
    Z[np.searchsorted(ul, la), np.searchsorted(uo, lo)] = z
    fig, ax, transform = map_axes(coords, extra=[(float(r["latitude"]), float(r["longitude"])) for r in boots])
    kw = {"transform": transform} if transform else {}
    cf = ax.contourf(uo, ul, Z, levels=14, cmap=SEQ + "", alpha=0.75, **kw)
    cb = fig.colorbar(cf, ax=ax, shrink=0.75)
    cb.set_label("log10(SSR / min SSR)  — lower = better fit", fontsize=8)
    if boots:
        ax.scatter([px(float(b["longitude"])) for b in boots], [float(b["latitude"]) for b in boots],
                   s=6, c="white", edgecolors=INK, linewidths=0.3, alpha=0.7, zorder=4,
                   label="bootstrap origins", **kw)
    draw_pops(ax, coords, kw)
    ax.scatter([px(origin[1])], [origin[0]], marker="*", s=260, c=ACCENT, edgecolors="white", zorder=6,
               label="ψ / TDOA origin" if located else "ψ / TDOA best point (edge of the search)", **kw)
    if div_origin:
        ax.scatter([px(div_origin[1])], [div_origin[0]], marker="D", s=70, c="#2563eb", edgecolors="white",
                   zorder=6, label="diversity-cline origin", **kw)
    ax.legend(loc="lower left", fontsize=7, frameon=True)
    ax.set_title("Origin of range expansion (ψ, time-difference-of-arrival)", fontsize=10, color=INK)
    return save(fig, outdir, "origin_psi_tdoa")


MAP_DATA = None        # folder of bundled Natural Earth shapefiles (--map-data); cartopy's own cache otherwise
_WARNED = set()


def warn_once(msg):
    if msg not in _WARNED:
        _WARNED.add(msg)
        print(f"WARNING: {msg}", file=sys.stderr)


def map_features(ext):
    """Land, ocean, coastline and borders, loaded now rather than when the figure is saved.

    cartopy fetches Natural Earth files lazily, while drawing, so on a compute node without internet the
    download failed inside savefig, past any fallback, and stopped the report. The files come with the
    pipeline (assets/natural_earth, --map-data); reading every geometry here makes a missing file fail
    inside map_axes, which then draws a plain map instead.
    """
    import socket
    import cartopy
    import cartopy.feature as cfeature
    if MAP_DATA:
        cartopy.config["pre_existing_data_dir"] = os.path.abspath(MAP_DATA)
    socket.setdefaulttimeout(20)          # a firewall that drops packets must not hang the report
    # 1:50m for regional maps (small islands are drawn), 1:110m for continental ones
    scale = "50m" if max(ext[1] - ext[0], ext[3] - ext[2]) < 60 else "110m"
    spec = [(("physical", "land"), {"facecolor": "#f3f4f6", "edgecolor": "none"}),
            (("physical", "ocean"), {"facecolor": "#e6eef5", "edgecolor": "none"}),
            (("physical", "coastline"), {"facecolor": "none", "linewidth": 0.4, "edgecolor": MUTED}),
            (("cultural", "admin_0_boundary_lines_land"), {"facecolor": "none", "linewidth": 0.3,
                                                           "edgecolor": "#cbd2d9"})]
    out = []
    for (cat, name), kw in spec:
        f = cfeature.NaturalEarthFeature(cat, name, scale)
        list(f.geometries())              # read (or fail) now
        out.append((f, kw))
    return out


def load_introductions(sdir):
    """Outputs of INTRODUCTIONS (bin/introductions.py), or None."""
    if not sdir:
        return None
    found = glob.glob(os.path.join(sdir, "**", "*introductions_summary.json"), recursive=True)
    if not found:
        return None
    stem = found[0][:-len("_summary.json")]
    fig = stem + "_tree.png"
    return {"summary": load_json(found[0]) or {}, "regions": read_tsv(stem + "_regions.tsv"),
            "clades": read_tsv(stem + "_clades.tsv"), "sources": read_tsv(stem + "_sample_sources.tsv"),
            "fig": fig if os.path.exists(fig) else None}


def introduction_verdicts(intro):
    """[(text, kind)] per region: separate lineages on the sample tree, and where its samples come from."""
    if not intro or not intro.get("regions"):
        return []
    out = []
    src = (intro.get("summary") or {}).get("sources_by_region") or {}
    tv = {r["region"]: r for r in intro["regions"] if r.get("snp_set") == "transversions"}
    for r in intro["regions"]:
        if r.get("snp_set") != "all" or r.get("evidence") == "one sample":
            continue
        reg, k = r["region"], r.get("clades", "")
        try:
            sp = float(r.get("split_support") or "nan")
        except ValueError:
            sp = float("nan")
        where = src.get(reg) or {}
        srcs = ", ".join(f"{n} closest to {p}" for p, n in sorted(where.items(), key=lambda x: -x[1]))
        tail = f" Closest other region of its samples (outgroup f3): {srcs}." if len(where) > 1 else ""
        t = tv.get(reg)
        if t and t.get("evidence") != r.get("evidence"):
            tail += f" On transversions only the evidence is {t.get('evidence')} (damage may contribute)."
        if r.get("evidence", "").startswith(("strong", "moderate")):
            out.append((f"Introductions: {reg} ({r['n_samples']} samples) holds more than one lineage "
                        f"({r['evidence'].split(':')[0]}: a clade joining some of its samples with "
                        f"{'other regions' if r.get('split_clade') else 'others'} has {sp:.0%} bootstrap support; "
                        f"{k} clades on the sample tree): consistent with separate introductions, or, for the "
                        f"region of origin, several old lineages.{tail}", "answer"))
        else:
            out.append((f"Introductions: {reg} ({r['n_samples']} samples) is consistent with one lineage "
                        f"(no clade splitting it has ≥ 70% bootstrap support; {k} clade(s) on the point tree)."
                        + tail, "answer"))
    cl = (intro.get("summary") or {}).get("closer_to_other_region") or []
    if cl:
        out.append((f"Samples closer (outgroup f3, z > 3) to another region than to their own: {', '.join(cl[:12])}"
                    + (" …" if len(cl) > 12 else "") + ". Each is a candidate separate introduction (or a "
                    "mislabelled sample); check them against the collection records.", "caveat"))
    return out


def lineage_dates(lin_dir, intro, a, samp_year):
    """Date each lineage of a region holding several: its two-population GADMA fit (LINEAGE_DATING) dated
    like the main splits, next to the oldest collection year of its specimens. Returns (rows, verdicts)."""
    lineages = {L["lineage"]: L for L in ((intro or {}).get("summary") or {}).get("lineages") or []}
    if not lineages:
        return [], []
    sums, cis = [], {}
    if lin_dir:
        sums = [s for s in (load_json(f) for f in sorted(glob.glob(os.path.join(lin_dir, "**", "*.summary.json"),
                                                                   recursive=True))) if s and s.get("set_id")]
        cis = gci.load_ci_dir(lin_dir)
    lrank, best = rank_topologies(sums, cis) if sums else ([], {})
    lstatus = set_status(lrank)
    tl = split_timeline(best, cis)[0] if best else []
    dkw = getattr(a, "dating_kw", None) or choose_dating_rate(a)[0]
    date_splits(tl, a.mutation_rate, sampling_year=samp_year, threshold_year=a.threshold_year, **dkw)
    by_lin = {}
    for r in tl:
        for p_ in r["pair"].split("|"):
            if p_ in lineages:
                by_lin[p_] = r
    fmt = lambda y: f"{-y:,} BCE" if y < 0 else f"{y} CE"   # noqa: E731
    rows, notes = [], []
    for name, L in lineages.items():
        r = dict(by_lin.get(name) or {})
        why_not = lstatus.get(r.get("set_id")) if r else None
        if why_not:
            # the fit exists but its optimum is not reproduced: report the raw numbers, read nothing from them
            for k in ("p_after_threshold", "vs_threshold"):
                r.pop(k, None)
        oldest = L.get("oldest_year")
        oldest = int(oldest) if str(oldest).lstrip("-").isdigit() else None
        row = {"lineage": name, "region": L.get("region"), "source": L.get("source", ""),
               "n_samples": L.get("n_samples"), "samples": L.get("samples"),
               "fitted": "yes" if r else ("no: " + str(L.get("why_not") or "fit missing") if not L.get("fit")
                                          else "no: fit missing"),
               "oldest_year": oldest if oldest is not None else "", "oldest_sample": L.get("oldest_sample", "")}
        for k in ("split_time", "ci95_low", "ci95_high", "time_units", "units_mode", "fit_issues", "generations_low",
                  "generations_high", "years_low", "years_median", "years_high", "calendar_from", "calendar_to",
                  "p_after_threshold", "vs_threshold", "model_id"):
            if k in r:
                v = r[k]
                row[k] = "" if isinstance(v, float) and not np.isfinite(v) else v
        row["interpreted"] = ("" if not r else "no: " + "; ".join(why_not) if why_not else "yes")
        check = ""
        if why_not:
            check = (f"arrived no later than {oldest} (oldest specimen); the fitted date is not interpreted"
                     if oldest is not None else "fitted date not interpreted")
        elif oldest is not None and "calendar_from" in r:
            if r["calendar_from"] > oldest:
                check = (f"CONFLICT: the fitted date ({fmt(r['calendar_from'])} to {fmt(r['calendar_to'])}) is after "
                         f"the oldest specimen ({oldest}); the split is underestimated (museum specimens treated as "
                         "contemporary, or the fit), or that specimen is misassigned")
            elif r["calendar_to"] > oldest:
                check = f"bounded by the oldest specimen: {fmt(r['calendar_from'])} to {oldest}"
            else:
                check = "consistent with the oldest specimen"
        elif oldest is not None:
            check = f"arrived no later than {oldest} (oldest specimen)"
        row["check"] = check
        rows.append(row)
        src = f" from {L['source']}" if L.get("source") else ""
        if why_not:
            notes.append((f"Introduction dating: {name} ({L.get('n_samples')} samples{src}): NOT INTERPRETED — "
                          + "; ".join(why_not) + f"; {check}.", "caveat"))
            continue
        if r and "calendar_from" in r:
            when = (f"{r['years_low']:,.0f}–{r['years_high']:,.0f} years before sampling ({fmt(r['calendar_from'])} "
                    f"to {fmt(r['calendar_to'])})"
                    + (f"; P(after {a.threshold_year}) = {r['p_after_threshold']:.2f}" if "p_after_threshold" in r else ""))
        elif r:
            when = (f"split time {r['split_time']:.4g} {r.get('time_units') or ''}".rstrip()
                    + (f" (95% CI {r['ci95_low']:.4g}–{r['ci95_high']:.4g})"
                       if np.isfinite(r.get("ci95_low", np.nan)) else "")
                    + ({"relative": "; relative units: give --mutation_rate (and --generation_time) for years",
                        "fixed": "; one fixed --sequence_length: not dated (absolute units need the callable length: "
                                 "--callable_length or the --input route)"}.get(r.get("units_mode"), "")
                       if r.get("units_mode") != "absolute" else ""))
        else:
            when = ("not dated with a model in this run" if not lin_dir else
                    "not fitted (" + (str(L.get("why_not")) if not L.get("fit") else "fit missing") + ")")
        if not r and not check and not lin_dir:             # no fits in this run (--demography without gadma): nothing to say
            continue
        txt = f"Introduction dating: {name} ({L.get('n_samples')} samples{src}): {when}"
        if check:
            txt += f"; {check}"
        elif oldest is not None:
            txt += f"; oldest specimen {oldest}"
        if r.get("fit_issues"):
            txt += f". WARNING: {r['fit_issues']}"
        notes.append((txt + ".", "caveat" if check.startswith("CONFLICT") or r.get("fit_issues") else "answer" if r or check else "note"))
    if rows and any(r_.get("fitted") == "yes" for r_ in rows):
        notes.append(("Introduction dates are split times from the lineage's sampled source; if its true source was "
                      "an unsampled population, the introduction is younger than the split. They are not corrected "
                      "for museum collection times; the oldest-specimen bound is.", "note"))
    return rows, notes


def map_axes(coords, extra=()):
    pts = list(coords.values()) + list(extra)
    lats = [p[0] for p in pts]
    lons = [px(p[1]) for p in pts]
    pad = max(2.0, 0.15 * max(max(lats) - min(lats), max(lons) - min(lons)))
    ext = [min(lons) - pad, max(lons) + pad, min(lats) - pad, max(lats) + pad]
    fig = None
    try:
        import cartopy.crs as ccrs
        feats = map_features(ext)
        fig = plt.figure(figsize=(8, 6))
        proj = ccrs.PlateCarree(central_longitude=PLOT_C)    # data are given as px() longitudes in this frame
        ax = plt.axes(projection=proj)
        ax.set_extent(ext, crs=proj)
        for f, kw in feats:
            ax.add_feature(f, **kw)
        gl = ax.gridlines(draw_labels=True, linewidth=0.2, color="#cbd2d9")
        gl.top_labels = gl.right_labels = False
        return fig, ax, proj
    except Exception as e:
        if fig is not None:
            plt.close(fig)
        warn_once(f"maps drawn without coastlines ({type(e).__name__}: {e})")
        fig, ax = plt.subplots(figsize=(8, 6))
        ax.set_xlim(ext[0], ext[1])
        ax.set_ylim(ext[2], ext[3])
        ax.set_xlabel("Longitude")
        if PLOT_C:
            from matplotlib.ticker import FuncFormatter
            ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{(x + PLOT_C + 180) % 360 - 180:.0f}"))
        ax.set_ylabel("Latitude")
        ax.set_aspect(1 / max(0.2, math.cos(math.radians(np.mean(lats)))))
        style(ax)
        return fig, ax, None


def draw_pops(ax, coords, kw, sizes=None):
    for p, (la, lo) in coords.items():
        s = 60 if sizes is None else sizes.get(p, 60)
        ax.scatter([px(lo)], [la], s=s, c=INK, edgecolors="white", linewidths=0.8, zorder=5, **kw)
        ax.annotate(p, (px(lo), la), xytext=(5, 5), textcoords="offset points", fontsize=8, color=INK,
                    zorder=7, **({"xycoords": kw["transform"]._as_mpl_transform(ax)} if kw else {}))


def fig_spread(best_runs, coords, origin, outdir, div_rows, origin_units=None):
    figs = {}
    sizes = None
    if div_rows:
        h = {r["population"]: float(r["He_snp_mean"]) for r in div_rows if r["He_snp_mean"] not in ("nan", "")}
        if h:
            hmin, hmax = min(h.values()), max(h.values())
            sizes = {p: 40 + 260 * ((v - hmin) / (hmax - hmin) if hmax > hmin else 0.5) for p, v in h.items()}
    for sid, run in best_runs.items():
        if "demes" not in run:
            continue
        use_o = origin if (origin_units is None or all(p in origin_units for p in run["population_order"])) else None
        loc = place_demes(run, coords, use_o)
        sub = {p: coords[p] for p in run["population_order"] if p in coords} or coords
        fig, ax, transform = map_axes(sub, extra=[v for v in loc.values()])
        loc = {k: (v[0], px(v[1])) for k, v in loc.items()}
        kw = {"transform": transform} if transform else {}
        times = [s["time"] for s in run["splits"]] or [1]
        tmax = max(times)
        cmap = plt.get_cmap("viridis")
        for s in run["splits"]:
            c = s["child"]
            for a in s["ancestors"]:
                if a in loc and c in loc and loc[a] != loc[c]:
                    col = cmap(1 - s["time"] / tmax if tmax else 0.5)
                    ax.annotate("", xy=(loc[c][1], loc[c][0]), xytext=(loc[a][1], loc[a][0]),
                                arrowprops=dict(arrowstyle="-|>", color=col, lw=2.2,
                                                connectionstyle="arc3,rad=0.18", shrinkA=6, shrinkB=8),
                                zorder=3, **({"xycoords": transform._as_mpl_transform(ax),
                                              "textcoords": transform._as_mpl_transform(ax)} if transform else {}))
                    mx, my = (loc[a][1] + loc[c][1]) / 2, (loc[a][0] + loc[c][0]) / 2
                    ax.text(mx, my, f"{s['time']:.3g}", fontsize=7, color=col, zorder=6, **kw,
                            bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.8))
        # recent migration (epoch touching present)
        mig = [m for m in run["migrations"] if m.get("rate") and m.get("end_time", 1) == 0]
        if mig:
            rmax = max(m["rate"] for m in mig)
            for m in mig:
                if m["source"] in loc and m["dest"] in loc:
                    a, c = loc[m["source"]], loc[m["dest"]]
                    ax.annotate("", xy=(c[1], c[0]), xytext=(a[1], a[0]),
                                arrowprops=dict(arrowstyle="->", color=MUTED, lw=0.5 + 2.5 * m["rate"] / rmax,
                                                linestyle="--", connectionstyle="arc3,rad=-0.25",
                                                shrinkA=8, shrinkB=8, alpha=0.8),
                                zorder=2, **({"xycoords": transform._as_mpl_transform(ax),
                                              "textcoords": transform._as_mpl_transform(ax)} if transform else {}))
        root = [d["name"] for d in run["demes"] if not d["ancestors"]]
        for r in root:
            if r in loc:
                ax.scatter([loc[r][1]], [loc[r][0]], marker="*", s=280, c=ACCENT, edgecolors="white",
                           zorder=6, **kw)
                ax.annotate("ancestral\n(" + r + ")", (loc[r][1], loc[r][0]), xytext=(6, -16),
                            textcoords="offset points", fontsize=7, color=ACCENT,
                            **({"xycoords": transform._as_mpl_transform(ax)} if transform else {}))
        draw_pops(ax, coords=sub, kw=kw, sizes=sizes)
        unit = run.get("time_units", "")
        ax.set_title(f"{sid}: inferred spread (best topology {run.get('newick', '')})\n"
                     f"solid = splits (label: time, {unit}); dashed = present-day migration; "
                     f"point size = diversity", fontsize=9, color=INK)
        figs[sid] = save(fig, outdir, f"spread_map_{sid}")
    return figs


def fig_specimen_surface(grid, boots, pts, org, outdir):
    sc = {r["sample"]: (float(r["latitude"]), float(r["longitude"])) for r in pts}
    la = np.array([float(r["latitude"]) for r in grid])
    lo = np.round(px(np.array([float(r["longitude"]) for r in grid])), 6)
    z = np.log10(np.array([float(r["rel_ssr"]) for r in grid]))
    ul, uo = np.unique(la), np.unique(lo)
    Z = np.full((len(ul), len(uo)), np.nan)
    Z[np.searchsorted(ul, la), np.searchsorted(uo, lo)] = z
    fig, ax, tr = map_axes(sc, extra=[(float(b["latitude"]), float(b["longitude"])) for b in boots])
    kw = {"transform": tr} if tr else {}
    cf = ax.contourf(uo, ul, Z, levels=14, cmap=SEQ, alpha=0.7, **kw)
    fig.colorbar(cf, ax=ax, shrink=0.75).set_label("log10(SSR / min SSR)", fontsize=8)
    if boots:
        ax.scatter([px(float(b["longitude"])) for b in boots], [float(b["latitude"]) for b in boots], s=6, c="white",
                   edgecolors=INK, linewidths=0.3, alpha=0.7, zorder=4, **kw)
    pops = sorted({r["population"] for r in pts})
    cmap = plt.get_cmap("tab10")
    psi = np.array([float(r["mean_signed_psi"]) for r in pts])
    size = 25 + 90 * (psi.max() - psi) / (np.ptp(psi) or 1)  # bigger = closer to origin
    for k, p in enumerate(pops):
        idx = [i for i, r in enumerate(pts) if r["population"] == p]
        ax.scatter([px(float(pts[i]["longitude"])) for i in idx], [float(pts[i]["latitude"]) for i in idx],
                   s=size[idx], color=cmap(k % 10), edgecolors="white", linewidths=0.6, zorder=5, label=p, **kw)
    ax.scatter([px(org["longitude"])], [org["latitude"]], marker="*", s=260, c=ACCENT, edgecolors="white", zorder=6,
               label="origin", **kw)
    ax.legend(fontsize=7, loc="lower left", frameon=True)
    ax.set_title("Per-specimen ψ / TDOA (point size: closer to origin by mean ψ)", fontsize=10, color=INK)
    return save(fig, outdir, "origin_psi_per_specimen")


def fig_div_stats(rows, outdir):
    rows = [r for r in rows if r.get("He_snp_mean") not in ("", "nan")]
    if not rows:
        return None
    rows.sort(key=lambda r: -float(r["He_snp_mean"]))
    names = [r["population"] for r in rows]
    he = [float(r["He_snp_mean"]) for r in rows]
    td = [float(r["tajimas_D"]) if r.get("tajimas_D") not in ("", "nan", None) else np.nan for r in rows]
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.2))
    axes[0].barh(names, he, color=MUTED)
    axes[0].invert_yaxis()
    axes[0].set_xlabel("Expected heterozygosity at SNPs")
    axes[1].barh(names, td, color=[ACCENT if v > 0 else "#2563eb" for v in td])
    axes[1].invert_yaxis()
    axes[1].axvline(0, color=INK, lw=0.6)
    axes[1].set_xlabel("Tajima's D (projected)")
    for ax in axes:
        style(ax)
    fig.tight_layout()
    return save(fig, outdir, "diversity_tajimasD")


def fig_damage(rows, outdir, threshold):
    pts = [r for r in rows if r.get("year") not in (None, "", "None") and r.get("ct_ga_fraction") not in ("", "nan")]
    if not pts:
        return None
    fig, ax = plt.subplots(figsize=(6, 3.6))
    pops = sorted({r["population"] for r in pts})
    cmap = plt.get_cmap("tab10")
    for k, p in enumerate(pops):
        rr = [r for r in pts if r["population"] == p]
        ax.scatter([int(r["year"]) for r in rr], [float(r["ct_ga_fraction"]) for r in rr], s=30,
                   color=cmap(k % 10), label=p, edgecolors="white", linewidths=0.5)
    ax.axvline(threshold, color=ACCENT, ls="--", lw=1)
    ax.set_xlabel("Collection year")
    ax.set_ylabel("C>T / G>A fraction of private singletons")
    ax.set_title("DNA-damage proxy by specimen age (dashed: old-specimen cutoff)", fontsize=9)
    ax.legend(fontsize=7, frameon=False, bbox_to_anchor=(1.01, 1), loc="upper left")
    style(ax)
    return save(fig, outdir, "damage_by_year")


def fig_admixture(adm, popmap, outdir):
    Ks = sorted(k for k in adm["Q"] if k >= 2)[:6]
    if not Ks:
        return None
    samples = adm["samples"]
    pops = [popmap.get(s_, "?") for s_ in samples]
    pop_order = list(dict.fromkeys(sorted(pops)))
    Qb = adm["Q"][adm["best_K"]] if adm["best_K"] in adm["Q"] else adm["Q"][Ks[-1]]
    order = sorted(range(len(samples)), key=lambda i: (pop_order.index(pops[i]), -Qb[i].max(), int(np.argmax(Qb[i]))))
    cmap = plt.get_cmap("tab10")
    fig, axes = plt.subplots(len(Ks), 1, figsize=(max(7, 0.13 * len(samples) + 2), 1.1 * len(Ks) + 0.9), sharex=True)
    axes = np.atleast_1d(axes)
    for ax, K in zip(axes, Ks):
        Q = adm["Q"][K][order]
        bottom = np.zeros(len(order))
        for k in range(K):
            ax.bar(range(len(order)), Q[:, k], bottom=bottom, width=1.0, color=cmap(k % 10), linewidth=0)
            bottom += Q[:, k]
        ax.set_ylim(0, 1)
        ax.set_yticks([])
        ax.set_ylabel(f"K={K}" + (" *" if K == adm["best_K"] else ""), rotation=0, ha="right", va="center", fontsize=8)
        for sp in ("top", "right", "left"):
            ax.spines[sp].set_visible(False)
        pos = 0
        for p in pop_order:
            n = sum(1 for i in order if pops[i] == p)
            ax.axvline(pos - 0.5, color="white", lw=1.2)
            pos += n
    pos, ticks, labs = 0, [], []
    for p in pop_order:
        n = sum(1 for i in order if pops[i] == p)
        ticks.append(pos + n / 2 - 0.5)
        labs.append(p)
        pos += n
    axes[-1].set_xticks(ticks, labs, fontsize=8, rotation=30, ha="right")
    axes[-1].set_xlim(-0.5, len(order) - 0.5)
    axes[0].set_title("ADMIXTURE ancestry proportions (* = lowest cross-validation error)", fontsize=10)
    return save(fig, outdir, "admixture")


def fig_admixture_cv(adm, outdir):
    if not adm["cv"]:
        return None
    fig, ax = plt.subplots(figsize=(4, 2.8))
    ks = [r["K"] for r in adm["cv"]]
    cv = [r["cv_error"] for r in adm["cv"]]
    ax.plot(ks, cv, "-o", color=INK, ms=4)
    ax.scatter([adm["best_K"]], [min(cv)], s=80, color=ACCENT, zorder=3)
    ax.set_xlabel("K")
    ax.set_ylabel("cross-validation error")
    style(ax)
    return save(fig, outdir, "admixture_cv")


def fig_outgroup_f3(rows, outdir):
    if not rows:
        return None
    pops = sorted({r["pop_1"] for r in rows} | {r["pop_2"] for r in rows})
    k = len(pops)
    M = np.full((k, k), np.nan)
    for r in rows:
        i, j = pops.index(r["pop_1"]), pops.index(r["pop_2"])
        M[i, j] = M[j, i] = float(r["f3"])
    order = np.argsort(-np.nanmean(M, axis=1))
    M = M[np.ix_(order, order)]
    labs = [pops[i] for i in order]
    fig, ax = plt.subplots(figsize=(1.2 + 0.55 * k, 1.0 + 0.5 * k))
    im = ax.imshow(M, cmap="viridis")
    ax.set_xticks(range(k), labs, rotation=90, fontsize=8)
    ax.set_yticks(range(k), labs, fontsize=8)
    for i in range(k):
        for j in range(k):
            if np.isfinite(M[i, j]):
                ax.text(j, i, f"{M[i, j]:.3f}", ha="center", va="center", fontsize=6,
                        color="white" if M[i, j] < np.nanmean(M) else "black")
    fig.colorbar(im, ax=ax, shrink=0.8).set_label(f"outgroup f3 ({rows[0]['outgroup']})", fontsize=8)
    ax.set_title("Shared drift (outgroup f3; higher = more shared history)", fontsize=9)
    return save(fig, outdir, "outgroup_f3")


def fig_treemix(model, outdir):
    lay = sio.treemix_layout(model["stem"]) if model else None
    if not lay:
        return None
    fig, ax = plt.subplots(figsize=(6.5, 0.45 * len(lay["labels"]) + 1.5))
    for x0, y0, x1, y1 in lay["segments"]:
        ax.plot([x0, x0], [y0, y1], color=INK, lw=1.2)
        ax.plot([x0, x1], [y1, y1], color=INK, lw=1.2)
    for x, y, name in lay["labels"]:
        ax.text(x, y, " " + name, va="center", fontsize=9, color=INK)
    cmap = plt.get_cmap("YlOrRd")
    for (x0, y0, x1, y1, w), mg in zip(lay["arrows"], model["migrations"] + [{}] * len(lay["arrows"])):
        ax.annotate("", xy=(x1, y1), xytext=(x0, y0),
                    arrowprops=dict(arrowstyle="-|>", color=cmap(0.35 + 0.65 * min(w / 0.5, 1)), lw=2,
                                    connectionstyle="arc3,rad=0.25"))
        ax.text((x0 + x1) / 2, (y0 + y1) / 2, f"{w:.2f}", fontsize=7, color=ACCENT)
    xs = [s_[2] for s_ in lay["segments"]] + [l[0] for l in lay["labels"]]
    ax.set_xlim(-0.02 * max(xs), max(xs) * 1.25)
    ax.set_yticks([])
    ax.set_xlabel("drift parameter")
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
    ve = model.get("variance_explained")
    ax.set_title(f"TreeMix, m = {model['m']} migration edge(s)"
                 + (f", {ve * 100:.2f}% of variance explained" if ve is not None else "")
                 + "\n(arrows: migration, labelled with weight)", fontsize=9)
    return save(fig, outdir, f"treemix_m{model['m']}")


def fig_ci(ci, title, outdir, name):
    rows = [r for r in ci.get("parameters", []) if r.get("kind") in ("time", "size", "migration", "pulse")
            and np.isfinite(r.get("value", np.nan))]
    if not rows:
        return None
    kinds = [k for k in ("time", "size", "migration", "pulse") if any(r["kind"] == k for r in rows)]
    fig, axes = plt.subplots(len(kinds), 1, figsize=(7.5, 0.6 + sum(0.32 * sum(r["kind"] == k for r in rows) + 0.5 for k in kinds)),
                             squeeze=False)
    for ax, k in zip(axes[:, 0], kinds):
        rr = [r for r in rows if r["kind"] == k]
        y = np.arange(len(rr))
        v = np.array([r["value"] for r in rr])
        lo = np.array([r["ci95_low"] for r in rr])
        hi = np.array([r["ci95_high"] for r in rr])
        ax.hlines(y, lo, hi, color=MUTED, lw=3)
        ax.scatter(v, y, color=ACCENT, zorder=3, s=22)
        ax.set_yticks(y, [r["description"][:55] for r in rr], fontsize=7)
        ax.set_xscale("log")
        ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        ax.invert_yaxis()
        ax.set_xlabel({"time": f"time ({ci.get('time_units', '')})", "size": "population size",
                       "migration": "migration rate", "pulse": "pulse proportion"}[k], fontsize=8)
        style(ax)
    axes[0, 0].set_title(title, fontsize=9)
    fig.tight_layout()
    return save(fig, outdir, name)


def fig_psi_heatmap(pairs, outdir):
    if not pairs:
        return None
    pops = list(dict.fromkeys([r["pop_i"] for r in pairs] + [r["pop_j"] for r in pairs]))
    k = len(pops)
    M = np.full((k, k), np.nan)
    Zs = np.full((k, k), np.nan)
    for r in pairs:
        i, j = pops.index(r["pop_i"]), pops.index(r["pop_j"])
        v = float(r["psi"])
        M[i, j], M[j, i] = v, -v
        try:
            z = float(r["z"])
            Zs[i, j], Zs[j, i] = z, -z
        except ValueError:
            pass
    order = np.argsort(np.nanmean(M, axis=1))
    M, Zs = M[np.ix_(order, order)], Zs[np.ix_(order, order)]
    labs = [pops[i] for i in order]
    lim = np.nanmax(np.abs(M)) or 1
    fig, ax = plt.subplots(figsize=(1.2 + 0.55 * k, 1.0 + 0.5 * k))
    im = ax.imshow(M, cmap="RdBu_r", vmin=-lim, vmax=lim)
    ax.set_xticks(range(k), labs, rotation=90, fontsize=8)
    ax.set_yticks(range(k), labs, fontsize=8)
    for i in range(k):
        for j in range(k):
            if np.isfinite(Zs[i, j]) and abs(Zs[i, j]) >= 3:
                ax.text(j, i, "•", ha="center", va="center", fontsize=8, color="white")
    cb = fig.colorbar(im, ax=ax, shrink=0.8)
    cb.set_label("ψ(row, column)", fontsize=8)
    ax.set_title("Directionality index ψ\n(red: row farther from origin; • |z| ≥ 3)", fontsize=9)
    return save(fig, outdir, "psi_matrix")


CLINE_LABEL = {"He_snp_mean": "Expected heterozygosity at SNPs", "pi_per_callable_bp": "π per callable bp"}


def fig_cline(div_rows, coords, origin, outdir, label, stat="He_snp_mean"):
    rows = [r for r in div_rows if r["population"] in coords and r.get(stat) not in (None, "nan", "")]
    if len(rows) < 3 or origin is None:
        return None
    d = np.array([haversine(origin[0], origin[1], *coords[r["population"]]) for r in rows])
    h = np.array([float(r[stat]) for r in rows])
    b, a = np.polyfit(d, h, 1)
    r = np.corrcoef(d, h)[0, 1]
    fig, ax = plt.subplots(figsize=(5.5, 4))
    ax.scatter(d, h, s=40, c=INK, zorder=3)
    for di, hi, rr in zip(d, h, rows):
        ax.annotate(rr["population"], (di, hi), xytext=(4, 3), textcoords="offset points", fontsize=7)
    xs = np.linspace(0, d.max() * 1.05, 50)
    ax.plot(xs, a + b * xs, color=ACCENT, lw=1.5)
    ax.set_xlabel(f"Distance from the {label} (km)")
    ax.set_ylabel(CLINE_LABEL.get(stat, stat))
    ax.set_title(f"Serial-founder cline  r = {r:.2f}, R² = {r*r:.2f}", fontsize=10)
    style(ax)
    return save(fig, outdir, "diversity_cline")


def fig_topologies(rows, outdir):
    if not rows:
        return None
    sets = list(dict.fromkeys(r["set_id"] for r in rows))
    fig, axes = plt.subplots(1, len(sets), figsize=(4.2 * len(sets), 3.2), squeeze=False)
    for ax, sid in zip(axes[0], sets):
        rr = [r for r in rows if r["set_id"] == sid and r.get("delta_score") is not None]
        use_c = True
        labels = [r["newick"].rstrip(";") + ("" if r["model_id"] == "default" else f"  [{r['model_id']}]") for r in rr]
        vals = [r["delta_score"] for r in rr]
        cols = [ACCENT if v == 0 else MUTED for v in vals]
        ax.barh(range(len(rr)), vals, color=cols)
        ax.set_yticks(range(len(rr)), labels, fontsize=7)
        ax.invert_yaxis()
        ax.set_xlabel(f"Δ{crit_short(rr[0]['criterion']) if rr else ''} from best (0 = best; < 4 not distinguishable)",
                      fontsize=8)
        ax.axvline(4 if use_c else 2, color=INK, lw=0.6, ls=":")
        ax.set_title(sid, fontsize=9)
        style(ax)
    fig.suptitle("GADMA: support for alternative topologies", fontsize=9)
    fig.tight_layout()
    return save(fig, outdir, "topology_support")


# --------------------------------------------------------------------------- #
def pair_split_times(run):
    return sg.pair_split_times(run.get("demes", []), run.get("population_order", []))


# ---- verdict grouping: answers to the study questions, caveats that change how to read them, data notes
_ANSWER = [r"best fit is topology", r"places the origin", r"orders them from nearest", r"^Diversity declines",
           r"origin estimates are", r"founder event", r"closest to the geographic origin", r"split/epoch times",
           r"years before sampling", r"^Cross-set consistency", r"^Per-specimen", r"^Divergence .* fitted in sets"]
_CAVEAT = [r"^WARNING", r"WARNING:", r"poorly", r"INCONSISTENT", r"DISAGREE", r"does NOT agree", r"not converge",
           r"not reproduced", r"provisional", r"^Too few bootstrap", r"lopsided", r"reference bias", r"may be partly",
           r"removed by the sample QC", r"too narrow", r"not on one scale", r"single mutation rate",
           r"^Excluded before analysis", r"change when old specimens are excluded", r"more singletons than",
           r"Godambe CIs were not available", r"orders the populations differently", r"shows multilocus LD",
           r"^Flagged as mixed", r"cannot decide"]


def classify_verdict(text):
    """(kind, flagged): kind in answer / caveat / note; flagged = an answer that carries its own warning."""
    import re
    hit = lambda pats: any(re.search(p, text) for p in pats)   # noqa: E731
    if hit(_ANSWER):
        return "answer", hit(_CAVEAT)
    return ("caveat", False) if hit(_CAVEAT) else ("note", False)


VERDICT_SECTIONS = [("answer", "Answers"), ("caveat", "Caveats that change interpretation"), ("note", "Data notes")]


class Verdicts(list):
    """Verdict lines with their kind, set where each line is written (append/extend with kind=).
    Lines added without a kind are classified from their wording (classify_verdict)."""

    def __init__(self, *a):
        super().__init__(*a)
        self.kinds = {}

    def append(self, text, kind=None):
        super().append(text)
        if kind:
            self.kinds[len(self) - 1] = kind

    def extend(self, items, kind=None):
        for t in items:
            self.append(t, kind)


def classify_all(verdicts):
    """(kind, flagged) per line: the kind given where the line was written, else classify_verdict;
    continuation lines ('  · …') stay with the line they belong to; an answer whose text carries a
    warning is flagged."""
    import re
    kinds = getattr(verdicts, "kinds", {})
    out, last = [], ("note", False)
    for i, v in enumerate(verdicts):
        if v.lstrip().startswith("·"):
            last = (last[0], False)
        elif i in kinds:
            k = kinds[i]
            last = (k, k == "answer" and any(re.search(p_, v) for p_ in _CAVEAT))
        else:
            last = classify_verdict(v)
        out.append(last)
    return out


def verdict_html(verdicts):
    esc = html.escape
    grouped = {k: [] for k, _ in VERDICT_SECTIONS}
    for v, (k, flagged) in zip(verdicts, classify_all(verdicts)):
        grouped[k].append(("⚠ " if flagged else "") + v)
    out = ""
    for k, title in VERDICT_SECTIONS:
        if not grouped[k]:
            continue
        items = "".join("<li>" + esc(v) + "</li>" for v in grouped[k])
        if k == "note":
            out += ('<details class="card"><summary><b>' + title + "</b> (" + str(len(grouped[k]))
                    + ")</summary><ul>" + items + "</ul></details>")
        else:
            out += ('<div class="card' + (" caveats" if k == "caveat" else "") + '"><b>' + title + "</b><ul>"
                    + items + "</ul></div>")
    return out


def parse_range(text):
    """'lo,hi' -> (lo, hi) floats, or None."""
    if text in (None, "", "null"):
        return None
    lo, hi = (float(x) for x in str(text).split(","))
    return (min(lo, hi), max(lo, hi))


def date_splits(tl_rows, mu=None, mu_range=None, g=None, g_range=None, sampling_year=None, threshold_year=None,
                sampling_note="", n_draws=20000, seed=42, museum=None, rate_y=None, cap_y=None):
    """Date absolute-unit split times with the uncertainty of the rates, by Monte Carlo.

    Each draw takes the split time from its fitted 95% CI (log-normal, so the CI is its central 95%; the
    point estimate when there is no CI), a mutation rate and a generation time log-uniformly from their
    ranges (fixed values without ranges). Times in generations scale as 1/rate; years = generations x
    generation time. Reports the central 95% of the dates, their median, and, with a threshold year (e.g. a
    known introduction or settlement date), P(after threshold_year).
    Fit problems (fit_issues) are stated with every date. Returns verdict lines; edits rows in place.

    rate_y: draws of the substitution rate per site per YEAR (the temporal signal). Then years = t x mu / rate_y,
    with no generation time (generations = years / generation time, if one is given) and no mutation-rate range.
    cap_y: an upper bound on the rate per year (the temporal signal's, when it is no clock): draws of
    mutation rate / generation time above it are removed."""
    notes = []
    if not tl_rows or not mu:
        return notes
    rng = np.random.default_rng(seed)
    loguni = lambda lo, hi: np.exp(rng.uniform(np.log(lo), np.log(hi), n_draws)) if hi > lo else np.full(n_draws, lo)  # noqa: E731
    mus = loguni(*mu_range) if mu_range else np.full(n_draws, mu)
    gl, gh = g_range or ((g, g) if g else (None, None))
    gs = loguni(gl, gh) if gl is not None else None
    ry = None
    if rate_y is not None:
        rate_y = np.asarray([v for v in rate_y if v > 0], float)
        if len(rate_y):
            ry = rng.choice(rate_y, n_draws)
    cap_txt = ""
    if ry is None and cap_y and gs is not None:
        ok = mus / gs <= cap_y
        if ok.mean() < 0.01:
            notes.append(f"The rate range is faster than the specimens allow throughout (mutation rate / generation "
                         f"time above {cap_y:.3g} per site per year in {100 * (1 - ok.mean()):.0f}% of draws); the "
                         "dates below use the whole range, but the range itself is in doubt.")
        else:
            keep = np.flatnonzero(ok)
            idx = rng.choice(keep, n_draws)
            mus, gs = mus[idx], gs[idx]
            if ok.mean() < 0.999:
                cap_txt = (f"; draws faster than {cap_y:.3g} per site per year removed "
                           f"({100 * (1 - ok.mean()):.0f}%: the specimens' collection years rule them out)")
    for r in tl_rows:
        if r.get("units_mode") != "absolute":
            continue
        in_years = str(r.get("time_units", "")).lower().startswith("year")
        if in_years and not g:
            continue        # cannot go back to generations without the generation time GADMA used
        conv = (1.0 / g) if in_years else 1.0
        has_ci = bool(np.isfinite(r.get("ci95_low", np.nan)) and np.isfinite(r.get("ci95_high", np.nan))
                      and r["ci95_low"] > 0 and r["ci95_high"] > 0)
        if has_ci:
            m_log = (np.log(r["ci95_low"]) + np.log(r["ci95_high"])) / 2
            sd = max((np.log(r["ci95_high"]) - np.log(r["ci95_low"])) / (2 * 1.96), 1e-9)
            t = np.exp(rng.normal(m_log, sd, n_draws)) * conv
        else:
            t = np.full(n_draws, r["split_time"] * conv)
        r["dating_includes_ci"] = has_ci
        if ry is not None:
            years = t * mu / ry
            if gs is not None:
                r["generations_low"], r["generations_high"] = (float(x) for x in np.percentile(years / gs, [2.5, 97.5]))
            r["dating_rate"] = "temporal signal"
        else:
            gens = t * mu / mus
            r["generations_low"], r["generations_high"] = (float(x) for x in np.percentile(gens, [2.5, 97.5]))
            if gs is None:
                continue
            years = gens * gs
            r["dating_rate"] = "mutation rate range" + (" (trimmed by temporal signal)" if cap_txt else "")
        r["years_low"], r["years_median"], r["years_high"] = (float(x) for x in np.percentile(years, [2.5, 50, 97.5]))
        if sampling_year:
            cal = sampling_year - years
            r["calendar_from"], r["calendar_to"] = (int(round(x)) for x in np.percentile(cal, [2.5, 97.5]))
            if threshold_year is not None:
                p = float(np.mean(cal >= threshold_year))
                r["p_after_threshold"] = p
                r["vs_threshold"] = "after" if p >= 0.95 else ("before" if p <= 0.05 else "uncertain")
        # corrected for museum sampling times (MUSEUM_BIAS): divide by a draw of the replicate bias; the
        # simulation counts time back from the most recent collection, so the dates do too
        mb = (museum or {}).get((r["set_id"], r["pair"]))
        if mb and mb.get("draws"):
            b = rng.choice(np.asarray(mb["draws"], float), n_draws)
            yc = years / b
            r["museum_bias"] = float(mb["bias"])
            r["years_low_corrected"], r["years_median_corrected"], r["years_high_corrected"] = (
                float(x) for x in np.percentile(yc, [2.5, 50, 97.5]))
            ref = mb.get("latest_year") or sampling_year
            if ref:
                calc = ref - yc
                r["calendar_from_corrected"], r["calendar_to_corrected"] = (
                    int(round(x)) for x in np.percentile(calc, [2.5, 97.5]))
                if threshold_year is not None:
                    pc = float(np.mean(calc >= threshold_year))
                    r["p_after_threshold_corrected"] = pc
                    r["vs_threshold_corrected"] = "after" if pc >= 0.95 else ("before" if pc <= 0.05 else "uncertain")
    dated = [r for r in tl_rows if "calendar_from" in r]
    if not dated:
        if any(r.get("units_mode") == "absolute" for r in tl_rows) and gl is None and ry is None:
            notes.append("Split times are in generations; give --generation_time (or --generation_time_range) "
                         "to date them in years.")
        return notes
    if ry is not None:
        lo_, hi_ = np.percentile(ry, [2.5, 97.5])
        rng_txt = (f"substitution rate {lo_:.3g}–{hi_:.3g} per site per year, from the specimens' collection years; "
                   "no generation time needed")
    else:
        rng_txt = (f"mutation rate {mus.min():.3g}–{mus.max():.3g}" if mu_range else f"mutation rate {mu:.3g} (fixed)") + \
                  (f", generation time {gl:g}–{gh:g} y" if g_range else f", generation time {gl:g} y (fixed)") + cap_txt
    fmt = lambda y: f"{-y:,} BCE" if y < 0 else f"{y} CE"   # noqa: E731
    for r in dated:
        p = r.get("p_after_threshold")
        issues = r.get("fit_issues", "")
        verdict_txt = ""
        if p is not None:
            what = {"after": f"after {threshold_year}",
                    "before": f"before {threshold_year}",
                    "uncertain": f"the data do not decide whether this separation is before or after {threshold_year}"
                    }[r["vs_threshold"]]
            if issues:   # do not state a conclusion the fit cannot carry
                what = f"would read as: {what} — but only if the fit were reliable"
            verdict_txt = f"; P(after {threshold_year}) = {p:.2f} — {what}"
        notes.append(f"{r['set_id']}: split {r['pair'].replace('|', '–')} dated {r['years_low']:,.0f}–"
                     f"{r['years_high']:,.0f} years before sampling (median {r['years_median']:,.0f}; "
                     f"{fmt(r['calendar_from'])} to {fmt(r['calendar_to'])}){verdict_txt}. [{rng_txt}"
                     + ("" if r["dating_includes_ci"] else "; no fitted CI, point estimate only") + "]"
                     + (f" WARNING: {issues}, so this date is less certain than its range." if issues else ""))
        if "years_low_corrected" in r and "calendar_from_corrected" in r:
            b = r["museum_bias"]
            pc_txt = (f"; P(after {threshold_year}) = {r['p_after_threshold_corrected']:.2f} (uncorrected {p:.2f})"
                      if "p_after_threshold_corrected" in r else "")
            how = ("look older than it is" if b > 1.02 else "look younger than it is" if b < 0.98 else "barely move")
            notes.append(f"{r['set_id']}: split {r['pair'].replace('|', '–')} corrected for collection times: treating the "
                         f"museum specimens as contemporary makes this split {how} (bias ×{b:.2f}, parametric "
                         f"bootstrap with the real collection years). Corrected: {r['years_low_corrected']:,.0f}–"
                         f"{r['years_high_corrected']:,.0f} years before the latest collection "
                         f"({fmt(r['calendar_from_corrected'])} to {fmt(r['calendar_to_corrected'])}){pc_txt}.")
    if ry is None and not (mu_range and g_range):
        notes.append("Dates use a single mutation rate and/or generation time, so their ranges hold sampling noise "
                     "only. Give --mutation_rate_range and --generation_time_range: rate uncertainty usually "
                     "dominates.")
    if sampling_note:
        notes.append(sampling_note)
    return notes


TEMPORAL_FIELDS = ["n_specimens", "oldest_year", "newest_year", "year_span", "snps_passing_callable_rules",
                   "snps_failing_callable_rules", "polarised_snps", "transversion_snps", "ancestral_callable_fraction",
                   "snp_survival", "randomisation_populations", "old_specimens", "depth_check", "slope_per_year",
                   "slope_ci95", "p_date_randomisation", "p_date_randomisation_within_populations",
                   "rate_per_site_per_year", "rate_ci95", "rate_upper_bound", "rate_range_tested",
                   "fast_end_ruled_out", "slow_end_ruled_out", "usable", "verdict", "warning"]


def choose_dating_rate(a):
    """Which rate dates the splits, from --dating-rate, the temporal signal and the given rate.

    Returns (date_splits keyword arguments, [(verdict text, kind)], temporal-signal table rows). The keywords
    replace mu_range / g / g_range where needed; a.mutation_rate stays the rate GADMA used (needed to undo it)."""
    tsf, mode = getattr(a, "temporal_signal", None), getattr(a, "dating_rate", "auto")
    ts = load_json(tsf) if tsf else None
    ts = ts if ts and "n_specimens" in ts else None
    kw = {"mu_range": parse_range(a.mutation_rate_range), "g": a.generation_time,
          "g_range": parse_range(a.generation_time_range), "rate_y": None, "cap_y": None}
    notes, rows = [], []
    if not a.mutation_rate and getattr(a, "summaries", True):
        notes.append(("No --mutation_rate was given, so GADMA's times are relative: comparable between population sets, but not "
                      "generations or years. Give your organism's rate per site per generation to date the splits"
                      + (" (the specimens' collection years then set the time scale, see the temporal signal below)"
                         if ts and ts.get("usable") else "") + ".", "caveat"))
    if ts:
        for k in TEMPORAL_FIELDS:
            v = ts.get(k)
            if isinstance(v, dict):         # nested results (depth check, old specimens): one row per field
                for kk, vv in v.items():
                    rows.append({"statistic": f"{k}.{kk}", "value": ", ".join(f"{x:.4g}" for x in vv)
                                 if isinstance(vv, list) else (f"{vv:.4g}" if isinstance(vv, float)
                                                               else ("" if vv is None else str(vv)))})
                continue
            rows.append({"statistic": k, "value": ", ".join(f"{x:.4g}" for x in v) if isinstance(v, list)
                         else (f"{v:.4g}" if isinstance(v, float) else ("" if v is None else str(v)))})
        if ts.get("slope_per_year") is None:
            notes.append((f"Temporal signal: {ts.get('verdict')}.", "note"))
        else:
            rate = (f"; rate {ts['rate_per_site_per_year']:.3g} per site per year (95% CI {ts['rate_ci95'][0]:.3g} to "
                    f"{ts['rate_ci95'][1]:.3g})" if ts.get("rate_ci95") else "")
            pw = ts.get("p_date_randomisation_within_populations")
            notes.append((f"Temporal signal ({ts['n_specimens']} dated specimens, {ts['oldest_year']:.0f}–"
                          f"{ts['newest_year']:.0f}): derived-allele share changes by {ts['slope_per_year']:.3g} per year"
                          f"{rate}; date randomisation p = {ts['p_date_randomisation']:.3f}"
                          + (f", within populations p = {pw:.3f}" if pw is not None else "")
                          + f". Verdict: {ts['verdict']}."
                          + (f" {ts['range_note'][0].upper()}{ts['range_note'][1:]}." if ts.get("range_note") else ""),
                          "caveat" if not ts.get("usable") else "note"))
            if ts.get("warning"):
                notes.append(("Temporal signal: " + ts["warning"] + ".", "caveat"))
            dc = ts.get("depth_check") or {}
            if dc.get("checked") and dc.get("depth_effect"):
                notes.append((f"Temporal signal, read depth: {dc['verdict']} (year and log depth r = "
                              f"{dc['r_year_vs_log_depth']:.2f})." + (f" {dc['note'][0].upper()}{dc['note'][1:]}."
                                                                      if dc.get("note") else ""), "caveat"))
            elif not dc.get("checked") and dc.get("reason"):
                notes.append((f"Temporal signal: read depth not checked ({dc['reason']}).", "note"))
    usable = bool(ts and ts.get("usable") and ts.get("rate_bootstrap_draws"))
    if mode in ("auto", "temporal") and usable:
        kw["rate_y"] = ts["rate_bootstrap_draws"]
        notes.append(("Split dates use the substitution rate per year from the specimens' collection years (temporal "
                      "signal), not the mutation-rate and generation-time ranges.", "note"))
    elif mode == "temporal":
        kw["g"] = kw["g_range"] = None
        notes.append(("--dating_rate temporal, but the specimens give no clock: splits are left in generations, "
                      "with no dates in years.", "caveat"))
    elif mode == "auto" and ts and ts.get("rate_ci95") and ts["rate_ci95"][1] > 0:
        kw["cap_y"] = ts["rate_ci95"][1]
    return kw, notes, rows


def load_museum_bias(ci_dir):
    """{(set_id, pair): {bias, draws, latest_year}} from MUSEUM_BIAS, and notes for sets it skipped."""
    out, notes = {}, []
    if not ci_dir:
        return out, notes
    for f in sorted(glob.glob(os.path.join(ci_dir, "**", "*.museum_bias.json"), recursive=True)):
        try:
            d = load_json(f)
        except Exception:
            continue
        if d.get("status") == "done":
            for pair, v in (d.get("pairs") or {}).items():
                out[(d["set_id"], pair)] = {"bias": v["museum_bias"], "draws": v.get("bias_draws") or [],
                                            "latest_year": d.get("latest_collection_year"),
                                            "n": v.get("n_reps")}
            if d.get("samples_older_than_their_population"):
                notes.append((f"{d['set_id']}: {d['samples_older_than_their_population']} specimen(s) were collected "
                              "before their population exists in the best model (the model's split is younger than "
                              "the specimen): the fitted split time conflicts with the collection dates.", "caveat"))
        elif d.get("status") in ("skipped", "failed") and d.get("reason") and d.get("reason") != "stub":
            notes.append((f"{d.get('set_id')}: museum-sample bias of the split times not estimated ({d['reason']}).", "note"))
    return out, notes


def fit_issues(run, c, m, lo):
    """Why a split time (and any date from it) is less trustworthy than its interval suggests."""
    out = []
    rf = (c or {}).get("refit") or {}
    method = str(rf.get("method", ""))
    if not (m and np.isfinite(lo)):
        out.append("no confidence interval")
    conv = ((c or {}).get("convergence") or {}).get("converged")
    if conv is False and not method.startswith("Godambe"):
        out.append("best model not at a likelihood optimum")
    if method.startswith("bootstrap") and rf.get("n_refits") and \
            (rf.get("refits_converged") or 0) < 0.8 * rf["n_refits"]:
        out.append("interval from bootstrap refits that did not converge (probably too narrow)")
    rc = run.get("repeat_convergence") or {}
    if rc.get("n_repeats") and (rc.get("n_at_best") or 0) < max(2, rc["n_repeats"] / 3):
        out.append("optimum not reproduced by the GADMA repeats")
    return out


def split_timeline(best, cis):
    """Pairwise divergence times (with Godambe CIs where a CI parameter matches) from the best fit of
    every population set, so the same pair can be compared across sets."""
    rows = []
    for sid, run in best.items():
        c = cis.get(run.get("run_id") or f"{run['set_id']}__{run['order_id']}") or {}
        tpar = [r for r in c.get("parameters", []) if r.get("kind") == "time"]
        for (a, b), t in pair_split_times(run).items():
            m = next((r for r in tpar if abs(float(r["value"]) - t) <= 1e-6 * max(1.0, abs(t))), None)
            lo = float(m["ci95_low"]) if m and np.isfinite(float(m.get("ci95_low", np.nan))) else np.nan
            hi = float(m["ci95_high"]) if m and np.isfinite(float(m.get("ci95_high", np.nan))) else np.nan
            # a refit CI is centred on the re-optimised value: report that point with it
            t_re = float(m.get("value_reoptimised", np.nan)) if m and m.get("value_reoptimised") not in (None, "") else np.nan
            point = t_re if np.isfinite(t_re) else t
            rows.append({"pair": f"{a}|{b}", "set_id": sid, "model_id": run.get("model_id", ""),
                         "fit_issues": "; ".join(fit_issues(run, c, m, lo)),
                         "topology": run.get("newick", ""), "split_time": point, "ci95_low": lo, "ci95_high": hi,
                         "split_time_gadma": t,
                         "ci_method": (m.get("ci_method") or "Godambe") if m and np.isfinite(lo) else "none",
                         "at_refit_bound": (m.get("at_refit_bound") or "") if m else "",
                         "units_mode": run.get("units_mode", "relative" if run.get("scaled_units") else "fixed"),
                         "comparable": run.get("times_comparable_across_sets", run.get("scaled_units", False)),
                         "time_units": run.get("time_units", "")})
    rows.sort(key=lambda r: (r["pair"], r["set_id"]))
    # cross-set agreement for pairs fitted in more than one set
    by = {}
    for r in rows:
        by.setdefault(r["pair"], []).append(r)
    checks = []
    for pair, rs in by.items():
        if len(rs) < 2:
            continue
        if not all(r["comparable"] for r in rs) or len({r["units_mode"] for r in rs}) > 1:
            checks.append({"pair": pair, "sets": ",".join(r["set_id"] for r in rs), "verdict": "not comparable "
                           "(a fixed --sequence_length was used, or units differ between sets)"})
            continue
        ts = [r["split_time"] for r in rs]
        have_ci = all(np.isfinite(r["ci95_low"]) and np.isfinite(r["ci95_high"]) for r in rs)
        if have_ci:
            lo, hi = max(r["ci95_low"] for r in rs), min(r["ci95_high"] for r in rs)
            v = "consistent (CIs overlap)" if lo <= hi else "INCONSISTENT (CIs do not overlap)"
        else:
            v = ("similar (within 2-fold; no CIs)" if max(ts) / max(min(ts), 1e-12) <= 2
                 else "differs > 2-fold (no CIs to judge)")
        if topologies_disagree([r["topology"] for r in rs]):
            v += "; note the best topologies resolve their shared populations differently"
        checks.append({"pair": pair, "sets": ",".join(r["set_id"] for r in rs),
                       "fold_range": max(ts) / max(min(ts), 1e-12), "verdict": v})
    return rows, checks


def fig_timeline(rows, outdir):
    rows = [r for r in rows if np.isfinite(r["split_time"])]
    if not rows:
        return None
    pairs = sorted({r["pair"] for r in rows})
    sets = sorted({r["set_id"] for r in rows})
    cols = plt.cm.tab10.colors
    fig, ax = plt.subplots(figsize=(7, 0.45 * len(pairs) * max(1, len(sets)) ** 0.5 + 1.6))
    for r in rows:
        y = pairs.index(r["pair"]) + (sets.index(r["set_id"]) - (len(sets) - 1) / 2) * (0.6 / max(len(sets), 1))
        k = sets.index(r["set_id"])
        if np.isfinite(r["ci95_low"]):
            ax.plot([r["ci95_low"], r["ci95_high"]], [y, y], color=cols[k % 10], lw=2, alpha=0.7)
        ax.plot(r["split_time"], y, "o", color=cols[k % 10], ms=5,
                label=r["set_id"] if r["set_id"] not in ax.get_legend_handles_labels()[1] else None)
    ax.set_yticks(range(len(pairs)))
    ax.set_yticklabels(pairs, fontsize=8)
    ax.set_xscale("log")
    ax.invert_xaxis()
    u = rows[0]["units_mode"]
    ax.set_xlabel("divergence time (" + ("generations" if u == "absolute" else "relative units, shared across sets"
                                         if u == "relative" else "per-set units — not comparable") + "; past ←)")
    ax.legend(fontsize=7, frameon=False, loc="best")
    style(ax)
    return save(fig, outdir, "split_timeline")


def pilot_summary(summaries, cis, full_fits, max_cpus, stuck=100):
    """Runtime and convergence of the pilot fit(s), and what they imply for the full run.
    stuck: the stopping rule the pilot ran with (--gadma_stuck_generations)."""
    rows, notes = [], []
    for sm in summaries:
        rid = sm.get("run_id") or f"{sm['set_id']}__{sm['order_id']}"
        rc = sm.get("repeat_convergence") or {}
        c = cis.get(rid) or {}
        conv = c.get("convergence", {}).get("converged") if c else None
        sec = sm.get("gadma_runtime_seconds")
        rows.append({"run_id": rid, "model_id": sm.get("model_id"), "runtime_hours": sec / 3600 if sec else None,
                     "cpus": sm.get("gadma_cpus"), "repeats": rc.get("n_repeats"),
                     "repeats_at_best": rc.get("n_at_best"), "tolerance_logL": rc.get("tolerance_logL"),
                     "gap_best_to_second_logL": rc.get("gap_to_second"),
                     "best_loglik": rc.get("best_loglik"), "hit_bounds": sm.get("hit_bounds"),
                     "godambe_converged": "" if conv is None else ("yes" if conv else "NO"),
                     "bootstrap_sufficient": c.get("bootstrap_sufficient") if c else None,
                     "resumes": sm.get("gadma_resumes"),
                     "_traces": sm.get("repeat_traces") or []})
    for r in rows:
        tr = r.pop("_traces")
        if tr:
            late = [t["repeat"] for t in tr if (t.get("fraction_of_time_to_best") or 0) > 0.9]
            fr = [t["fraction_of_time_to_best"] for t in tr if t.get("fraction_of_time_to_best") is not None]
            r["median_fraction_of_time_to_best"] = float(np.median(fr)) if fr else None
            if late:
                notes.append(f"{r['run_id']}: repeat(s) {', '.join(map(str, late))} found their best value in the last "
                             "10% of the run — they were still improving when GADMA stopped, so the search is not "
                             f"finished. Raise --gadma_stuck_generations (now {stuck}) and check the convergence "
                             "plot.")
            gaps = [t["longest_productive_gap"] for t in tr if t.get("longest_productive_gap") is not None]
            if gaps and not late:
                g = max(gaps)
                r["longest_productive_gap_generations"] = g
                sug = int(max(20, math.ceil(1.25 * g)))
                if sug < stuck:
                    notes.append(f"{r['run_id']}: no repeat improved after a pause longer than {g} generations, so "
                                 f"--gadma_stuck_generations {sug} (now {stuck}) would have stopped no repeat before an "
                                 "improvement it went on to find, and shortens every stage that has stalled.")
                else:
                    notes.append(f"{r['run_id']}: repeats still improved after pauses of up to {g} generations, close to "
                                 f"the stopping rule ({stuck}): keep --gadma_stuck_generations {stuck}, or raise it to "
                                 f"{sug} for more certainty.")
        n, k = r["repeats"] or 0, r["repeats_at_best"] or 0
        need = repeats_needed(n) if n else 0
        if n > 1 and k >= need:
            notes.append(f"{r['run_id']}: {k} of {n} repeats reach the best log-likelihood "
                         f"(within {r['tolerance_logL']:.1f} logL) — "
                         f"the optimum is reproducible with {n} repeats.")
        elif n:
            gap = r["gap_best_to_second_logL"]
            notes.append(f"{r['run_id']}: only {k} of {n} repeats reach the best log-likelihood (need {need}"
                         f"{'' if gap is None else f'; gap to the next: {gap:.1f} logL'}). Increase --gadma_repeats "
                         f"(e.g. {max(2 * n, 10)}) or GADMA iterations before the full run.")
        if r["godambe_converged"] == "NO":
            notes.append(f"{r['run_id']}: Godambe check says the best model is not at an optimum (gradient / "
                         "curvature) — CIs and CLAIC will be unavailable; longer optimisation is needed.")
        if r["hit_bounds"]:
            notes.append(f"{r['run_id']}: some parameters hit their bounds (often a migration rate at 0 or a time "
                         "at its limit) — consider the no-migration variant or a simpler structure.")
        if r["bootstrap_sufficient"] is False:
            notes.append(f"{r['run_id']}: too few bootstrap spectra for this model's parameters — raise --n_bootstrap.")
        if r["runtime_hours"] and full_fits:
            cpus = r["cpus"] or 1
            par = max(1, max_cpus // cpus) if max_cpus else None   # None: a cluster, every fit its own job
            if r["repeats"] and cpus < r["repeats"]:
                notes.append(f"{r['run_id']}: {r['repeats']} repeats ran on {cpus} CPUs, i.e. in "
                             f"{-(-r['repeats'] // cpus)} batches; give GADMA >= {r['repeats']} CPUs to run them at once.")
            if par:
                wall = (f"≈ {full_fits * r['runtime_hours'] / par:.1f} h wall time on this machine, {par} fit(s) at a "
                        f"time ({max_cpus} CPUs)")
            else:
                wall = ("on a cluster every fit is its own job, so wall time approaches that of the slowest fit "
                        f"(≈ {r['runtime_hours']:.1f} h here) when the queue runs them side by side")
            notes.append(f"Projected full run: {full_fits} fits × {r['runtime_hours']:.2f} h ≈ "
                         f"{full_fits * r['runtime_hours'] * cpus:.0f} CPU-hours; {wall}. Other models (1,1,1, "
                         "no-migration) are usually faster; other population sets differ with sample size.")
    return rows, notes


def fig_traces(run, outdir):
    tr = run["repeat_traces"]
    fig, ax = plt.subplots(figsize=(6.5, 3.6))
    sg.draw_traces(ax, tr)
    ax.set_xlabel("hours (optimisation stages concatenated)")
    ax.set_ylabel("best log-likelihood so far")
    ax.legend(fontsize=7, frameon=False, ncol=2)
    style(ax)
    rid = (run.get("run_id") or run["set_id"]).replace("/", "_")
    return save(fig, outdir, f"convergence_{rid}")


def fit_quality(best):
    """Goodness of fit of the best model of each set, from the Anscombe residuals: overall, by region of
    the spectrum (where the model misses), and the polarization check (summarize_gadma.py)."""
    rows, notes = [], []
    req = [r for r in best.values() if r.get("ancestral_misid_requested") and not r.get("ancestral_misid_fitted")]
    if req:
        notes.append("Ancestral misidentification was requested (--ancestral_misid) but these GADMA fits have no "
                     "misidentification parameter: they were run by stock GADMA 2.0.3, which ignores the setting for "
                     "structure models (pipeline >= 1.25.0 runs it through gadma_patched.py, which fixes this). Fits, "
                     "residuals, CIs and refits use the unfolded spectrum; the polarization check in "
                     "goodness_of_fit.tsv estimates the misassigned share afterwards. Rerun to fit it.")
    fitted = {sid: r for sid, r in best.items() if r.get("p_misid") is not None}
    if fitted:
        notes.append("Ancestral misidentification was fitted with the demography (GADMA p_misid): "
                     + "; ".join(f"{sid} {r['p_misid']:.3f}" for sid, r in sorted(fitted.items()))
                     + ". Residuals, CIs (p_misid has its own Godambe interval) and refits use the unfolded spectrum "
                     "with that share applied to the model.")
    for sid, run in best.items():
        g = run.get("goodness_of_fit")
        if not g:
            continue
        f3 = g.get("fraction_abs_gt3")
        lvl = ("good" if f3 is not None and f3 <= 0.01 else "moderate" if f3 is not None and f3 <= 0.05
               else "poor" if f3 is not None else "")
        row = {"set_id": sid, "topology": run.get("newick", ""), "model_id": run.get("model_id", ""),
               "cells": g.get("n_cells"), "rms_residual": g.get("rms_residual"),
               "max_abs_residual": g.get("max_abs_residual"), "fraction_abs_residual_gt3": f3, "fit": lvl}
        row["spectrum"] = g.get("spectrum", "")
        row["misfit_pattern"] = g.get("misfit_pattern", "")
        for reg, v in (g.get("regions") or {}).items():
            k = reg.replace(" ", "_").replace("-", "_")
            row[f"{k}_fraction_gt3"] = v.get("fraction_abs_gt3")
            row[f"{k}_mean_residual"] = v.get("mean_residual")
        pol = g.get("polarization") or {}
        if pol.get("checked"):
            fit_ = pol.get("p_misid_source") == "fitted by GADMA"
            row.update({"p_misid_fitted": pol.get("p_misid") if fit_ else None,
                        "p_misid_post_hoc": pol.get("p_misid_extra") if fit_ else pol.get("p_misid"),
                        "misid_loglik_gain": pol.get("loglik_gain"),
                        "fraction_gt3_folded": pol.get("fraction_abs_gt3_folded"),
                        "fraction_gt3_with_misid": pol.get("fraction_abs_gt3_with_misid"),
                        "polarization_signal": pol.get("signal")})
        for p, m in (g.get("marginal") or {}).items():
            row[f"{p}_singletons_obs_over_exp"] = m.get("singleton_obs_over_exp")
        rows.append(row)
        if g.get("misfit_pattern") and lvl in ("poor", "moderate"):
            notes.append(f"{sid}: where the model misses — {g['misfit_pattern']} (goodness_of_fit.tsv, by region).")
        if pol.get("signal") == "fitted" and (pol.get("p_misid_extra") or 0) >= 0.01:
            notes.append(f"{sid}: polarization — {pol['note']}.")
        if pol.get("signal") == "strong":
            notes.append(f"{sid}: polarization — {pol['note']}: about {pol['p_misid']:.1%} of SNPs look misassigned "
                         f"(logL gain {pol['loglik_gain']:.0f}); |residual| > 3 in "
                         f"{pol['fraction_abs_gt3_unfolded']:.0%} of cells unfolded, "
                         f"{pol['fraction_abs_gt3_folded']:.0%} folded. Check the outgroup polarization "
                         "(Ancestral_alleles sheet) or fit the folded spectrum (--ancestral none).")
        if lvl == "poor":
            notes.append(f"{sid}: the best model fits the SFS poorly ({f3 * 100:.0f}% of cells have |residual| > 3; "
                         "expected < 1% for a good fit, a few % with linked SNPs). Every candidate is then wrong in "
                         "some way — inspect the residual plots for the populations and frequencies it misses before "
                         "interpreting parameters.")
        elif lvl == "moderate":
            notes.append(f"{sid}: the best model fits the SFS moderately ({f3 * 100:.1f}% of cells with |residual| > 3).")
        hi = [(p, m["singleton_obs_over_exp"]) for p, m in (g.get("marginal") or {}).items()
              if m.get("singleton_obs_over_exp") and m["singleton_obs_over_exp"] > 1.25]
        if hi:
            notes.append(f"{sid}: more singletons than the model predicts in "
                         + ", ".join(f"{p} ({v:.2f}×)" for p, v in hi)
                         + " — consistent with genotyping error or DNA damage in old specimens, or a recent "
                           "expansion the model lacks.")
    return rows, notes


def topologies_disagree(newicks):
    """True when trees resolve the populations they share differently (different population sets
    always give different newick strings, which alone is no disagreement)."""
    trees = []
    for n in set(newicks):
        try:
            trees.append(tcons.parse_newick(n))
        except Exception:
            return False
    if len(trees) < 2:
        return False
    shared = set.intersection(*[set(tcons.leaves(t)) for t in trees])
    if len(shared) < 3:
        return False
    sets = [{tr for tr in tcons.triplets_of(t) if set((*tr[0], tr[1])) <= shared} for t in trees]
    return any(a != sets[0] for a in sets[1:])


def repeat_agreement(best):
    """Do repeats at the best likelihood agree on the reported values? (summary 'repeat_parameters')"""
    rows, notes = [], []
    for sid, run in best.items():
        rp = run.get("repeat_parameters") or {}
        st = rp.get("status")
        if not st:
            continue
        for q in rp.get("quantities", []):
            rows.append({"set_id": sid, "run_id": run.get("run_id"), "status": st, "quantity": q["quantity"],
                         "kind": q["kind"], "fold_range": q.get("fold_range"),
                         "agree": "" if q.get("agree") is None else ("yes" if q["agree"] else "NO"),
                         "values_by_repeat": "; ".join(f"{k}: {v:.4g}" for k, v in q["values"].items()),
                         "note": ""})
        if not rp.get("quantities"):   # untestable / unavailable: say why rather than leave the set out
            rows.append({"set_id": sid, "run_id": run.get("run_id"), "status": st, "quantity": "", "kind": "",
                         "fold_range": "", "agree": "", "values_by_repeat": "", "note": rp.get("note", "")})
        n = len(rp.get("repeats_at_best", []))
        if st == "disagree":
            bad = rp.get("disagreeing", [])
            worst = max((q["fold_range"] for q in rp.get("quantities", []) if q["quantity"] in bad), default=None)
            notes.append(f"{sid}: the {n} repeats that reach the best likelihood DISAGREE on "
                         + ", ".join(bad[:4]) + ("…" if len(bad) > 4 else "")
                         + (f" (up to {worst:.2f}-fold apart)" if worst else "")
                         + ": the likelihood is flat along a ridge, so the data constrain a combination of these "
                           "values rather than each one. Report them as the range across repeats, not as a point.")
        elif st == "agree" and rp.get("max_fold_range"):
            notes.append(f"{sid}: the {n} repeats at the best likelihood agree on divergence times and population "
                         f"sizes (largest difference {100 * (rp['max_fold_range'] - 1):.0f}%).")
    return rows, notes


def ci_method_notes(best, cis):
    """How the CIs of each set's best model were obtained, when not by Godambe at GADMA's optimum."""
    notes = []
    for sid, run in best.items():
        rf = (cis.get(run.get("run_id") or "") or {}).get("refit")
        if not rf or rf.get("status") == "not_needed":
            continue
        if rf.get("status") == "done":
            imp = rf.get("loglik_improvement")
            msg = (f"{sid}: Godambe CIs were not available at GADMA's optimum ({rf.get('reason')}); the CIs come "
                   f"from {rf.get('method')}")
            if imp is not None and imp > 0.01:
                msg += (f". Local re-optimisation raised the log-likelihood by {imp:.1f}, so GADMA had stopped short "
                        "of the optimum: point estimates in the split timeline are the re-optimised ones")
            notes.append(msg + "." + (" " + rf["warning"] if rf.get("warning") else ""))
        else:
            notes.append(f"{sid}: no CIs for the best model — Godambe failed ({rf.get('reason')}) and so did the "
                         "fallback. Run GADMA longer (more repeats, default stopping rules) and rerun.")
    return notes


def load_genotype_qc(qc_dir):
    """genotype_qc.py (mixtures, reference bias, diversity per bp) and callable_sites.py outputs."""
    if not qc_dir:
        return None

    def find(name):
        hits = glob.glob(os.path.join(qc_dir, "**", name), recursive=True)
        return hits[0] if hits else None
    js = find("genotype_qc_summary.json")
    if not js:
        return None
    return {"summary": load_json(js) or {}, "samples": read_tsv(find("genotype_qc_samples.tsv")),
            "populations": read_tsv(find("genotype_qc_populations.tsv")), "fig": find("genotype_qc.png"),
            "callable": load_json(find("callable_sites.json")) if find("callable_sites.json") else None}


def spearman_rho(x, y):
    """Spearman rank correlation (no ties handling beyond average ranks); None below 3 points."""
    if len(x) < 3:
        return None
    rx = np.argsort(np.argsort(x)).astype(float)
    ry = np.argsort(np.argsort(y)).astype(float)
    if rx.std() == 0 or ry.std() == 0:
        return None
    return float(np.corrcoef(rx, ry)[0, 1])


def genotype_qc_notes(gq, div_rows, origin_nearest, cline_stat="He_snp_mean"):
    """Verdict lines: mixtures, reference bias (and whether it touches the origin), per-bp vs per-SNP diversity."""
    if not gq:
        return []
    s = gq["summary"]
    notes = list(s.get("warnings", []))
    closest = s.get("closest_population_to_reference")
    if s.get("reference_bias_signal") and closest:
        hit = sorted({f"{k} ({v})" for k, v in origin_nearest.items() if v == closest})
        if hit:
            notes.append(f"The origin estimate(s) {', '.join(hit)} point at {closest}, the population closest to the "
                         "reference genome, while the reference-bias check is positive: this agreement may be partly "
                         "an artefact. Check with a reference from another lineage, or with stricter mapping "
                         "(--hc_min_mapq 30) and per-bp diversity.")
    pb = s.get("diversity_per_bp") or {}
    he = {r["population"]: float(r["He_snp_mean"]) for r in div_rows
          if r.get("He_snp_mean") not in (None, "", "nan") and r["population"] in pb}
    common = sorted(he)
    if len(common) >= 3:
        rho = spearman_rho([he[p] for p in common], [pb[p] for p in common])
        if rho is not None and rho < 0.5:
            if cline_stat == "pi_per_callable_bp":
                notes.append(f"Per-SNP heterozygosity would order the populations differently from diversity per "
                             f"callable bp (Spearman ρ = {rho:+.2f}): coverage differs between populations, which "
                             "is why the cline uses the per-bp measure.")
            else:
                notes.append(f"Diversity per callable bp orders the populations differently from the per-SNP "
                             f"heterozygosity used by the diversity cline (Spearman ρ = {rho:+.2f}): differences in "
                             "callable coverage between populations shape the cline. Per-bp values are in the "
                             "population table.")
    return notes


def load_clonality(qc_dir):
    if not qc_dir:
        return None
    hits = glob.glob(os.path.join(qc_dir, "**", "clonality_summary.json"), recursive=True)
    return load_json(hits[0]) if hits else None


def population_changes(path, qc):
    """Population refinement applied to this run's population models (scripts/refine_populations.py) and the
    related samples its QC removed. Returns (rows for population_refinement.tsv, verdict lines, html)."""
    rows, notes = [], []
    if path and os.path.exists(path):
        rows = read_tsv(path)
    rel_removed = [r for r in ((qc or {}).get("samples") or [])
                   if r.get("status") == "removed" and str(r.get("reason", "")).startswith("related")]
    if not rows and not rel_removed:
        return [], [], ""
    moved = [r for r in rows if r.get("action") == "relabelled"]
    out = [r for r in rows if r.get("action") == "excluded"]
    if rows:
        new_pops = {}
        for r in moved:
            new_pops.setdefault(r["new_population"], []).append(r["sample"])
        notes.append(("Population refinement applied (--refine_populations): GADMA, ψ/TDOA and the diversity cline "
                      f"use refined populations; {len(moved)} sample(s) were placed in new populations and {len(out)} "
                      "left out of these models. QC, structure and the introductions keep the original regions. "
                      + " ".join(f"{p} = {', '.join(ss)}." for p, ss in new_pops.items())
                      + (" Left out: " + "; ".join(f"{r['sample']} ({r['original_population']}: {r['reason']})"
                                                   for r in out[:12]) + ("; …" if len(out) > 12 else "") + "."
                         if out else ""), "caveat"))
    if rel_removed:
        notes.append(("Related samples removed by the QC (--remove_relatives; one of each related group is kept): "
                      + "; ".join(f"{r['sample']} ({r.get('population', '')}: {r['reason']})" for r in rel_removed)
                      + ".", "caveat"))
    esc = html.escape
    cols = ["sample", "original_population", "new_population", "action", "reason"]
    body = "".join("<tr>" + "".join(f"<td>{esc(str(r.get(c, '')))}</td>" for c in cols) + "</tr>"
                   for r in sorted(rows, key=lambda r: (r.get("action") == "unchanged", r.get("new_population", ""))))
    h = ("<h2>Population changes in this run</h2><p class=\"sub\">Populations of the SFS models (GADMA, ψ/TDOA, "
         "diversity cline) after the population refinement (--refine_populations); every sample stays in the QC, structure and introductions "
         "under its original region. Also in population_refinement.tsv.</p>")
    if rows:
        h += ("<div class=\"card scroll\"><table><thead><tr>" + "".join(f"<th>{c}</th>" for c in cols)
              + f"</tr></thead><tbody>{body}</tbody></table></div>")
    if rel_removed:
        h += ("<div class=\"card\"><p>Related samples removed by the QC: "
              + esc("; ".join(f"{r['sample']} ({r['reason']})" for r in rel_removed)) + "</p></div>")
    for r in rel_removed:
        rows.append({"sample": r["sample"], "original_population": r.get("population", ""), "new_population": "",
                     "action": "removed by QC", "reason": r.get("reason", "")})
    return rows, notes, h


def relatedness_notes(qs, mtests):
    """Related samples kept in the analysis, linked to founder events inferred for their population."""
    groups = (qs or {}).get("related_groups") or []
    if not groups:
        return []
    founders = {}
    for t in mtests:
        if t.get("test") == "founder" and t.get("delta") is not None and t["delta"] < 0.5 and t.get("grew") is not False:
            founders.setdefault(str(t["alternative"]).split(" from ")[0], []).append((t["set_id"], t["delta"]))
    notes = []
    removed = qs.get("relatives_removed")
    for grp in groups:
        g, p = grp["samples"], grp.get("population")
        msg = (f"Related samples in {p}: {', '.join(g)} (relatedness up to {grp.get('max_relatedness', 0):.2f}; "
               "about 0.5 for siblings or parent and offspring, 1 for clones). "
               + ("One of them was kept (--remove_relatives)." if removed else
                  "All were kept: relatives share alleles beyond what drift explains, which inflates drift in "
                  "their population's SFS, as a smaller population would."))
        if p in founders and not removed:
            sid, fr = founders[p][0]
            msg += (f" {p} is also inferred to be founded by a bottleneck ({sid}: {fr * 100:.0f}% of the source); "
                    "check that it holds with one of the related samples (--remove_relatives).")
        notes.append(msg)
    return notes


def clonality_notes(clon, mtests):
    """Flagged populations, and the ones that are also inferred to be bottlenecked."""
    if not clon or not clon.get("populations"):
        return []
    notes = []
    founders = {}
    for t in mtests:
        if t.get("test") == "founder" and t.get("delta") is not None and t["delta"] < 0.5:
            child = str(t["alternative"]).split(" from ")[0]
            founders.setdefault(child, []).append((t["set_id"], t["delta"]))
    rows = {r["population"]: r for r in clon["populations"]}
    flagged = clon.get("flagged", [])
    for p in flagged:
        r = rows[p]
        msg = (f"Clonality / inbreeding: {p} shows multilocus LD between unlinked loci (different contigs or > {clon.get('block_bp', 100000) // 1000} kb apart) "
               f"(r̄d = {r['rbard_unlinked']:.3f}, p = {r['p_rbard_unlinked']:.3g}) — clonal propagation, selfing or "
               "pooled subpopulations; the SFS models assume random mating.")
        if p in founders:
            sid, fr = founders[p][0]
            msg += (f" {p} is also inferred to be founded by a bottleneck ({sid}: {fr * 100:.0f}% of the source). "
                    "Clonal or inbred reproduction distorts the SFS in the same direction, so this bottleneck is not "
                    "established until it holds with the clonal structure removed (e.g. one sample per clonal "
                    "lineage) or is supported by independent evidence.")
        notes.append(msg)
    if not flagged:
        tested = [r for r in clon["populations"] if r.get("rbard_unlinked") is not None]
        if tested:
            notes.append("Clonality / inbreeding: no population shows strong multilocus LD between unlinked loci "
                         f"(r̄d ≤ 0.05 or not significant in all {len(tested)} tested) — consistent with the random "
                         "mating the SFS models assume.")
    return notes


def fig_clonality(clon, outdir):
    rows = [r for r in clon.get("populations", []) if r.get("rbard_unlinked") is not None or r.get("rbard") is not None]
    if not rows:
        return None
    fig, ax = plt.subplots(figsize=(6.5, 0.45 * len(rows) + 1.2))
    for y, r in enumerate(rows):
        v = r.get("rbard_unlinked") if r.get("rbard_unlinked") is not None else r.get("rbard")
        lo = r.get("rbard_unlinked_ci95_low") if r.get("rbard_unlinked") is not None else r.get("rbard_ci95_low")
        hi = r.get("rbard_unlinked_ci95_high") if r.get("rbard_unlinked") is not None else r.get("rbard_ci95_high")
        col = ACCENT if r.get("flag") else INK
        if lo is not None and hi is not None:
            ax.plot([lo, hi], [y, y], color=col, lw=2, alpha=0.6)
        ax.plot(v, y, "o", color=col, ms=6)
    ax.axvline(0, color=MUTED, lw=0.8)
    ax.axvline(0.05, color=ACCENT, lw=0.8, ls=":")
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([r["population"] for r in rows], fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel("r̄d between unlinked loci (95% jackknife CI); dotted: flag threshold")
    style(ax)
    return save(fig, outdir, "clonality_rbard")


def find_run_png(run, suffix):
    """The summary figure of exactly this run (a plain glob on the run id would also match e.g. its
    _nomig variant)."""
    rid = run.get("run_id") or f"{run['set_id']}__{run['order_id']}"
    return sorted(set(glob.glob(f"{rid}.summary{suffix}") + glob.glob(f"**/{rid}.summary{suffix}", recursive=True)))


def _point(r):
    """Point estimate of a CI row: the re-optimised value when the refit produced one, else GADMA's."""
    v = r.get("value_reoptimised")
    try:
        v = float(v)
    except (TypeError, ValueError):
        return r["value"]
    return v if np.isfinite(v) else r["value"]


def write_tsv(path, rows):
    if not rows:
        open(path, "w").close()
        return
    with open(path, "w", newline="") as fh:
        cols = list(dict.fromkeys(k for r in rows for k in r))   # rows may carry different columns
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", restval="")
        w.writeheader()
        w.writerows(rows)


def origin_ci_cells(ci, on_edge):
    """The two '95% CI' cells of an origin row: the bootstrap interval, or why there is none."""
    if not ci:
        return "", ""
    if on_edge or ci.get("degenerate"):
        why = ("not estimable: the optimum is on the grid edge" if on_edge else
               "not estimable: every bootstrap optimum is the same grid point")
        fe = ci.get("bootstrap_on_grid_edge")
        if fe is not None:
            why += f" ({fe:.0%} of bootstrap optima on the edge)"
        return why, why
    return ci.get("lat"), ci.get("lon")


def cline_is_weak(uncertainty):
    """The diversity cline does not place the origin: no better than chance, or it moves with the data or the populations."""
    cu = uncertainty or {}
    return ((cu.get("permutation_p") or 0) > 0.05 or cu.get("bootstrap_support_nearest", 1) < 0.7
            or any(x["shift_km"] > 2000 for x in cu.get("leave_one_out") or []))


def nearest_pop(pt, coords):
    return min(coords, key=lambda p: haversine(pt[0], pt[1], *coords[p]))


def load_qc(qc_dir):
    """Collect QC outputs (files may be flat or under figures/)."""
    if not qc_dir or not os.path.isdir(qc_dir):
        return None

    def find(name):
        hits = glob.glob(os.path.join(qc_dir, "**", name), recursive=True)
        return hits[0] if hits else None
    summ = load_json(find("qc_summary.json")) or {}
    sites = read_tsv(find("*site_filter_summary.tsv"))
    samples = read_tsv(find("sample_qc.tsv"))
    figs = [(t, find(f)) for t, f in (
        ("Per-sample missingness and heterozygosity", "sample_qc.png"),
        ("Pairwise genetic distance (clone detection)", "pairwise_distance.png"),
        ("PCA of retained samples — check that populations separate as expected", "pca.png"))]
    mapping = None
    mj = find("mapping_summary.json")
    if mj:   # variant-calling route (--input)
        mfigs = [(t, find(f)) for t, f in (
            ("C→T at 5' and G→A at 3' read ends by position (red: historical, grey: modern). Old DNA shows a "
             "peak at the first bases that fades within ~10 bp", "mapping_damage.png"),
            ("Mean non-duplicate depth per sample (dashed: --min_mean_depth)", "mapping_depth.png"))]
        mapping = {"summary": load_json(mj) or {}, "rows": read_tsv(find("read_mapping_qc.tsv")),
                   "figs": [f for f in mfigs if f[1]]}
    return {"summary": summ, "sites": sites, "samples": samples, "figs": [f for f in figs if f[1]],
            "mapping": mapping, "genotype": load_genotype_qc(qc_dir)}


MAPPING_COLS = [("sample", "sample"), ("population", "population"), ("historical", "historical"), ("year", "year"),
                ("mapping_rate", "mapped"), ("duplicate_rate", "duplicates"), ("mean_depth", "depth"),
                ("fragment_length_median", "fragment (median)"), ("ct1", "C→T pos 1"),
                ("ct_interior", "C→T interior"), ("mask_bp", "masked bp"), ("mismatch_interior", "mismatch vs ref"),
                ("flags", "flags")]


def mapping_html(m):
    if not m:
        return ""
    esc = html.escape
    s = m["summary"]
    warn = "".join(f"<li>{esc(w)}</li>" for w in s.get("warnings", [])) or "<li>No mapping warnings.</li>"
    head = "".join(f"<th>{esc(t)}</th>" for _, t in MAPPING_COLS)
    body = "".join("<tr>" + "".join(f"<td>{esc(str(r.get(k, '')))}</td>" for k, _ in MAPPING_COLS) + "</tr>"
                   for r in m["rows"])
    figs = "".join(f'<figure><img src="{b64(p)}" alt="{esc(t)}"><figcaption>{esc(t)}</figcaption></figure>'
                   for t, p in m["figs"])
    md = s.get("median_depth")
    masks = s.get("mask_bp_by_sample") or {}
    mode = str(s.get("damage_mask_bp", ""))
    mask_txt = ("Read ends masked before calling " + ("(from each sample's measured damage)" if mode == "auto" else f"({mode} bp, historical samples)")
                + ": " + (", ".join(f"{k} {v} bp" for k, v in sorted(masks.items())) if masks else "none") + ".")
    return f"""<h3>Read mapping and variant calling</h3>
<div class="card"><p>{s.get('n_samples', '?')} samples called with GATK HaplotypeCaller + joint genotyping
({s.get('n_historical', 0)} historical: overlapping pairs merged){f"; median depth {md:.1f}x" if md is not None else ""}.
{esc(mask_txt)}</p><ul>{warn}</ul></div>
<div class="card scroll"><table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table></div>
{figs}"""


def genotype_qc_html(gq):
    if not gq:
        return ""
    esc = html.escape
    s = gq["summary"]
    warn = "".join(f"<li>{esc(w)}</li>" for w in s.get("warnings", [])) or "<li>No mixed samples and no reference-bias trend.</li>"
    tests = "; ".join(f"{esc(t['label'])} vs divergence ρ = {t['rho']:+.2f} (p = {t['p']:.3f})"
                      for t in (s.get("reference_bias_tests") or {}).values())
    pcols = [("population", "population"), ("n_samples", "samples"), ("divergence_from_reference", "divergence from ref"),
             ("ref_fraction_at_hets", "ref share at hets"), ("missing_frac", "missing"), ("mapping_rate", "mapped"),
             ("callable_bp", "callable bp"), ("pi_per_callable_bp", "π / callable bp")]
    head = "".join(f"<th>{esc(t)}</th>" for _, t in pcols)
    body = "".join("<tr>" + "".join(f"<td>{esc(str(r.get(k, '')))}</td>" for k, _ in pcols) + "</tr>"
                   for r in gq["populations"])
    cal = gq.get("callable")
    cal_txt = (f"<p>Callable genome (GVCFs, same depth/GQ/call-rate rules as the SNPs): "
               f"{cal['joint_callable_bp']:,} of {cal['genome_length']:,} bp "
               f"({cal['joint_callable_fraction']:.1%}) jointly callable.</p>" if cal and cal.get("genome_length") else "")
    fig = (f'<figure><img src="{b64(gq["fig"])}" alt="genotype QC"><figcaption>Left: lopsided heterozygotes beyond '
           f'the binomial expectation (dashed: flag threshold) — mixtures/contamination. Right: reference-allele share '
           f'at heterozygotes against divergence from the reference (a rising trend = reference bias).</figcaption></figure>'
           if gq.get("fig") else "")
    return f"""<h3>Genotype QC: mixtures, reference bias, callable sites</h3>
<div class="card">{cal_txt}<ul>{warn}</ul><p class="small">{tests}</p></div>
<div class="card scroll"><table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table></div>
{fig}"""


def qc_html(qc):
    if not qc:
        return ""
    if not qc["summary"] and not qc["sites"]:   # --skip_qc: only the mapping part (if any)
        extra = mapping_html(qc.get("mapping")) + genotype_qc_html(qc.get("genotype"))
        return f"<h2>Data QC</h2>{extra}" if extra else ""
    esc = html.escape
    s = qc["summary"]
    warn = "".join(f"<li>{esc(w)}</li>" for w in s.get("warnings", [])) or "<li>No QC warnings.</li>"
    site_rows = "".join(f"<tr><td>{esc(r['step'])}</td><td>{esc(r['sites_remaining'])}</td>"
                        f"<td>{esc(r['description'])}</td></tr>" for r in qc["sites"])
    per_pop = "".join(f"<tr><td>{esc(p)}</td><td>{n}</td></tr>"
                      for p, n in s.get("samples_per_population_kept", {}).items())
    removed = [r for r in qc["samples"] if r.get("status") == "removed"]
    rem_rows = "".join(f"<tr><td>{esc(r['sample'])}</td><td>{esc(r['population'])}</td>"
                       f"<td>{esc(r['reason'])}</td></tr>" for r in removed[:200])
    figs = "".join(f'<figure><img src="{b64(p)}" alt="{esc(t)}"><figcaption>{esc(t)}</figcaption></figure>'
                   for t, p in qc["figs"])
    return f"""<h2>Data QC</h2>
<div class="card"><p><b>{s.get('samples_kept', '?')}</b> of {s.get('samples_in_vcf', '?')} samples retained
({s.get('removed_missingness', 0)} for missingness, {s.get('removed_clones', 0)} clones in
{s.get('clone_groups', 0)} clone groups, {s.get('removed_not_in_popmap', 0)} not in popmap).</p>
<ul>{warn}</ul></div>
<div class="grid2"><div class="card scroll"><table><thead><tr><th>site filter step</th><th>sites</th><th>rule</th></tr></thead><tbody>{site_rows}</tbody></table></div>
<div class="card scroll"><table><thead><tr><th>population</th><th>samples kept</th></tr></thead><tbody>{per_pop}</tbody></table></div></div>
{f'<div class="card scroll" style="margin-top:12px"><table><thead><tr><th>removed sample</th><th>population</th><th>reason</th></tr></thead><tbody>{rem_rows}</tbody></table></div>' if removed else ''}
{figs}
{mapping_html(qc.get("mapping"))}
{genotype_qc_html(qc.get("genotype"))}"""


def build_html(ctx, outdir):
    esc = html.escape
    fig_html = "".join(
        f'<figure><img src="{b64(p)}" alt="{esc(t)}"><figcaption>{esc(t)}</figcaption></figure>'
        for t, p in ctx["figs"] if p)
    rank_rows = "".join(
        "<tr>" + "".join(f"<td>{esc(str(r.get(k)) if r.get(k) is not None else 'NA')}</td>" for k in
                         ("set_id", "rank", "newick", "model_id", "ancestral_lineage", "criterion", "delta_score",
                          "gadma_loglik", "converged", "repeats_at_best", "status")) + "</tr>" for r in ctx["rank_rows"])
    orig_rows = "".join(
        "<tr>" + "".join(f"<td>{esc(str(v))}</td>" for v in r.values()) + "</tr>" for r in ctx["origin_rows"])
    verdict = verdict_html(ctx["verdict"])
    mapdata = json.dumps(ctx["mapdata"])
    gadma_html = "" if not ctx["rank_rows"] else (
        '<h2>GADMA fits ranked (topology × model)</h2><div class="card scroll"><table><thead><tr>'
        + "".join(f"<th>{h}</th>" for h in ("set", "rank", "topology", "model", "first label (ancestral lineage)", "criterion", "Δ",
                                            "logL (GADMA)", "converged", "repeats at best", "status"))
        + f"</tr></thead><tbody>{rank_rows}</tbody></table></div>")
    used = " + ".join((["GADMA topology comparison"] if ctx["rank_rows"] else [])
                      + (["DIYABC Random Forest"] if ctx.get("diyabc_html") else [])
                      + (["ψ/TDOA"] if any(r["evidence"] == "ψ / TDOA" for r in ctx["origin_rows"]) else [])
                      + (["diversity cline"] if any(r["evidence"] == "diversity cline" for r in ctx["origin_rows"]) else []))
    map_html = "" if not ctx["mapdata"]["pops"] else """<h2>Interactive map</h2>
<div id="map"></div>
<p class="sub">Shaded cells: ψ/TDOA fit (darker = better). ★ ψ origin, ◆ diversity-cline origin, small dots: bootstrap origins;
an origin is marked only if the data place it (see the origin estimates below).
Arrows: splits of the best GADMA topology per population set (ancestral demes placed at the origin estimate or the centroid of their descendants — a visual aid, not an inferred location).</p>"""
    origin_html = "" if not ctx["origin_rows"] else (
        '<h2>Origin estimates</h2><div class="card scroll"><table><thead><tr>'
        + "".join(f"<th>{esc(k)}</th>" for k in ctx["origin_rows"][0]) + f"</tr></thead><tbody>{orig_rows}</tbody></table></div>")
    page = f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Demographic Origin Report</title>
<link rel="stylesheet" href="https://unpkg.com/leaflet@1.9.4/dist/leaflet.css">
<script src="https://unpkg.com/leaflet@1.9.4/dist/leaflet.js"></script>
<style>
:root{{--ink:#1f2933;--muted:#616e7c;--line:#e4e7eb;--bg:#fbfaf8;--card:#fff;--accent:#c2410c}}
@media (prefers-color-scheme:dark){{:root:not([data-theme=light]){{--ink:#e4e7eb;--muted:#9aa5b1;--line:#323f4b;--bg:#14171a;--card:#1c2025}}}}
body{{margin:0;background:var(--bg);color:var(--ink);font:15px/1.55 ui-sans-serif,system-ui,-apple-system,"Segoe UI",sans-serif}}
main{{max-width:1080px;margin:0 auto;padding:28px 16px 60px}}
h1{{font-size:1.7rem;margin:.2rem 0}} h2{{font-size:1.15rem;margin:2.2rem 0 .6rem;border-bottom:1px solid var(--line);padding-bottom:.3rem}}
.caveats{{border-left:4px solid var(--accent)}} details.card summary{{cursor:pointer}} div.card+div.card,div.card+details.card{{margin-top:10px}}
.sub{{color:var(--muted)}} .card{{background:var(--card);border:1px solid var(--line);border-radius:10px;padding:14px 18px}}
#map{{height:520px;border-radius:10px;border:1px solid var(--line)}}
table{{border-collapse:collapse;width:100%;font-size:.86rem;font-variant-numeric:tabular-nums}}
th,td{{text-align:left;padding:6px 8px;border-bottom:1px solid var(--line)}} th{{color:var(--muted);font-weight:600}}
.scroll{{overflow-x:auto}} figure{{margin:0 0 22px}} figure img{{max-width:100%;background:#fff;border-radius:8px;border:1px solid var(--line)}}
figcaption{{color:var(--muted);font-size:.85rem}} code{{font-size:.85em}}
.grid2{{display:grid;grid-template-columns:2fr 1fr;gap:12px;margin-top:12px}} @media (max-width:700px){{.grid2{{grid-template-columns:1fr}}}}
.legend{{background:#fff;color:#1f2933;padding:6px 9px;border-radius:6px;font-size:12px;line-height:1.5}}
</style></head><body><main>
<h1>Demographic origin &amp; spread</h1>
<div class="sub">demorigin v{VERSION} · {used}{(' · ' + esc(ctx.get('run_label', ''))) if ctx.get('run_label') else ''}</div>
<h2>Summary</h2>{verdict}
{ctx.get("qc_html", "")}
{map_html}
{origin_html}
{ctx.get("div_html", "")}
{ctx.get("haplotype_html", "")}
{ctx.get("diyabc_html", "")}
{ctx.get("tree_html", "")}
{gadma_html}
{ctx.get("ci_html", "")}
{ctx.get("struct_html", "")}
{ctx.get("sens_html", "")}
<h2>Figures</h2>{fig_html}
<h2>Caveats</h2><div class="card"><ul>
<li>GADMA infers a population tree, sizes, times and migration rates; it does not place ancestors in space. Geographic origin comes from ψ/TDOA and the diversity cline, and the GADMA topology is used as an independent consistency check.</li>
<li>SFS methods assume randomly mating populations. Strong clonality or selfing inflates linkage and distorts the SFS — identical genotypes are collapsed by clone correction, and the r̄d test flags populations where the remaining genotypes still show clonal/inbred structure.</li>
{'<li>DIYABC compares only the histories it was given and assumes no migration after each founding; migration that went on for long can make the wrong one look best. Its times and sizes are relative.</li>' if ctx.get("diyabc_html") else ''}
<li>ψ requires correctly polarised alleles; a reference genome from an ingroup isolate (<code>--ancestral ref</code>) biases ψ toward that isolate's population.</li>
<li>TDOA assumes a single expansion from a point; admixture between expansions, long-distance dispersal or human-mediated movement violate this.</li>
</ul></div>
</main>
<script>
const D={mapdata};
if(D.pops.length)try{{
const map=L.map('map');
L.tileLayer('{TILE_URL}',{{attribution:'© OpenStreetMap, © CARTO',maxZoom:12}}).addTo(map);
const b=[];
if(D.grid.length){{const step=D.grid_step;const mx=Math.max(...D.grid.map(g=>g[2]));
D.grid.forEach(g=>{{const a=1-(g[2]/mx);if(a<0.05)return;L.rectangle([[g[0]-step/2,g[1]-step/2],[g[0]+step/2,g[1]+step/2]],{{stroke:false,fillColor:'#c2410c',fillOpacity:0.55*a*a}}).addTo(map);}});}}
D.boots.forEach(p=>L.circleMarker(p,{{radius:2,color:'#1f2933',weight:0.5,fillColor:'#fff',fillOpacity:0.9}}).addTo(map));
D.arrows.forEach(a=>{{L.polyline([a.from,a.to],{{color:a.color,weight:3,opacity:0.85}}).bindTooltip(a.label).addTo(map);
 L.circleMarker(a.to,{{radius:3,color:a.color,fillOpacity:1}}).addTo(map);}});
D.pops.forEach(p=>{{b.push([p.lat,p.lon]);L.circleMarker([p.lat,p.lon],{{radius:p.r,color:'#fff',weight:1.5,fillColor:'#1f2933',fillOpacity:0.95}})
 .bindTooltip(`<b>${{p.name}}</b><br>He = ${{p.he}}`,{{permanent:false}}).addTo(map);}});
if(D.psi_origin){{b.push(D.psi_origin);L.marker(D.psi_origin,{{icon:L.divIcon({{html:'<div style="font-size:26px;color:#c2410c;text-shadow:0 0 3px #fff">★</div>',className:'',iconSize:[26,26],iconAnchor:[13,15]}})}}).bindTooltip('ψ / TDOA origin').addTo(map);}}
if(D.div_origin){{b.push(D.div_origin);L.marker(D.div_origin,{{icon:L.divIcon({{html:'<div style="font-size:18px;color:#2563eb;text-shadow:0 0 3px #fff">◆</div>',className:'',iconSize:[18,18],iconAnchor:[9,10]}})}}).bindTooltip('diversity-cline origin').addTo(map);}}
map.fitBounds(L.latLngBounds(b).pad(0.25));
}}catch(e){{document.getElementById('map').innerHTML='<p style="padding:12px">Interactive map needs an internet connection (Leaflet + tiles). Static maps are below.</p>';}}
</script></body></html>"""
    with open(os.path.join(outdir, "demorigin_report.html"), "w") as fh:
        fh.write(page)


# --------------------------------------------------------------------------- #
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--summaries", nargs="*", default=[], help="GADMA summary JSONs")
    ap.add_argument("--psi-prefix", default=None)
    ap.add_argument("--div-prefix", default=None)
    ap.add_argument("--qc-dir", default=None, help="directory with VCF QC outputs")
    ap.add_argument("--structure-dir", default=None, help="f-stats / ADMIXTURE / TreeMix outputs")
    ap.add_argument("--ci-dir", default=None, help="GADMA_CI *.ci.json files")
    ap.add_argument("--lineage-dir", default=None, help="LINEAGE_DATING summaries (*.summary.json) and CIs (*.ci.json)")
    ap.add_argument("--tree-dir", default=None, help="TREE_CHECK outputs (*.tree_check.json, *.tree_check.tsv)")
    ap.add_argument("--haplotype-dir", default=None, help="HAPLOTYPE_CHECKS outputs (haplotype_checks.json, haplotype_*.tsv)")
    ap.add_argument("--diyabc-dir", default=None, help="DIYABC_SUMMARY outputs (diyabc_summary.json, diyabc_*.tsv)")
    ap.add_argument("--popmap", default=None, help="(QC-cleaned) popmap, for labelling ADMIXTURE plots")
    ap.add_argument("--run-label", default="", help="free text shown under the report title")
    ap.add_argument("--coords", default=None, help="population,latitude,longitude; without it no maps are drawn")
    ap.add_argument("--pilot", action="store_true", help="add the pilot-run summary")
    ap.add_argument("--pilot-full-fits", type=int, default=0, help="GADMA fits in the full run")
    ap.add_argument("--max-cpus", type=int, default=0,
                    help="CPUs of the machine running the full run (local executor); 0 = a cluster, one job per fit")
    ap.add_argument("--mutation-rate", type=float, default=None)
    ap.add_argument("--mutation-rate-range", default=None, help="lo,hi per site per generation")
    ap.add_argument("--temporal-signal", default=None, help="TEMPORAL_SIGNAL json (temporal_signal.py)")
    ap.add_argument("--dating-rate", choices=["auto", "temporal", "given"], default="auto",
                    help="auto: the temporal rate if it is a clock, else the rate range trimmed to what the "
                    "specimens allow; temporal: only the temporal rate; given: the rate range alone")
    ap.add_argument("--generation-time", type=float, default=None, help="years (the value GADMA used)")
    ap.add_argument("--generation-time-range", default=None, help="lo,hi years")
    ap.add_argument("--sampling-year", type=int, default=None, help="calendar year the dates count back from")
    ap.add_argument("--threshold-year", type=int, default=None,
                    help="compare split dates with this year (e.g. a known introduction date); none = no comparison")
    ap.add_argument("--map-data", default=None, help="folder of Natural Earth shapefiles in cartopy's layout "
                    "(assets/natural_earth); maps then need no internet")
    ap.add_argument("--stuck-generations", type=int, default=100,
                    help="GADMA's stopping rule in this run (--gadma_stuck_generations), for the pilot's advice")
    ap.add_argument("--min-repeats-agree", type=int, default=3,
                    help="GADMA repeats that must reach the best log-likelihood before a fit is interpreted")
    ap.add_argument("--population-refinement", default=None,
                    help="sample table from scripts/refine_populations.py (sample, original_population, "
                         "new_population, action, reason): reported as the population changes of this run")
    ap.add_argument("--outdir", default=".")
    ap.add_argument("--version", action="version", version=VERSION)
    a = ap.parse_args()
    global MAP_DATA, MIN_REPEATS_AGREE
    MAP_DATA = a.map_data
    MIN_REPEATS_AGREE = max(1, a.min_repeats_agree)
    os.makedirs(a.outdir, exist_ok=True)
    coords = read_coords(a.coords) if a.coords else {}      # none: a run without coordinates (--skip_origin)
    if coords:
        set_plot_frame([c[1] for c in coords.values()])

    summaries = [s for s in (load_json(p) for p in a.summaries) if s]

    popmap = {}
    if a.popmap and os.path.exists(a.popmap):
        for line in open(a.popmap):
            f = line.split()
            if len(f) >= 2 and not line.startswith("#"):
                popmap[f[0]] = f[1]
    adm = sio.read_admixture(a.structure_dir) if a.structure_dir else None
    tmx = sio.treemix_models(a.structure_dir) if a.structure_dir else []
    tbest = sio.best_treemix(tmx)
    sdir = a.structure_dir
    f3a = read_tsv((glob.glob(os.path.join(sdir, "**", "*_f3_admixture.tsv"), recursive=True) or [None])[0]) if sdir else []
    f3o = read_tsv((glob.glob(os.path.join(sdir, "**", "*_f3_outgroup.tsv"), recursive=True) or [None])[0]) if sdir else []
    f4 = read_tsv((glob.glob(os.path.join(sdir, "**", "*_f4.tsv"), recursive=True) or [None])[0]) if sdir else []
    intro = load_introductions(sdir)
    cis = {}
    if a.ci_dir:
        cis = gci.load_ci_dir(a.ci_dir)
    rank_rows, best = rank_topologies(summaries, cis) if summaries else ([], {})
    write_tsv(os.path.join(a.outdir, "topology_ranking.tsv"), rank_rows)
    # sets whose fits have not converged (repeats disagree, or no optimum) are not interpreted: their
    # topology, model tests, founder events, split times and dates are reported as data, not as findings
    status = set_status(rank_rows)
    best_ok = {sid: run for sid, run in best.items() if not status.get(sid)}
    tree_rows, tree_checks = load_tree_checks(a.tree_dir)
    write_tsv(os.path.join(a.outdir, "tree_check.tsv"), tree_rows)
    haplotype = load_findings(a.haplotype_dir, "haplotype_checks.json", a.outdir)
    diyabc = load_findings(a.diyabc_dir, "diyabc_summary.json", a.outdir)
    diyabc_origin = load_findings(a.diyabc_dir, "diyabc_origin_summary.json", a.outdir)
    mtests = model_tests(rank_rows, summaries, status, cis)
    write_tsv(os.path.join(a.outdir, "model_tests.tsv"), mtests)
    psi_sum = load_json(a.psi_prefix + "_summary.json") if a.psi_prefix else None
    psi_grid = read_tsv(a.psi_prefix + "_grid.tsv") if a.psi_prefix else []
    psi_boot = read_tsv(a.psi_prefix + "_bootstrap.tsv") if a.psi_prefix else []
    psi_pairs = read_tsv(a.psi_prefix + "_pairs.tsv") if a.psi_prefix else []
    div_sum = load_json(a.div_prefix + "_summary.json") if a.div_prefix else None
    div_rows = read_tsv(a.div_prefix + "_by_pop.tsv") if a.div_prefix else []

    psi_o = ((psi_sum["origin"]["latitude"], psi_sum["origin"]["longitude"])
             if psi_sum and psi_sum.get("origin") else None)
    o_units = (psi_sum or {}).get("origin", {}).get("units") or (div_sum or {}).get("origin", {}).get("units") or list(coords)
    coords_o = {p: coords[p] for p in o_units if p in coords}
    spec_grid = read_tsv(a.psi_prefix + "_specimen_grid.tsv") if a.psi_prefix else []
    spec_boot = read_tsv(a.psi_prefix + "_specimen_bootstrap.tsv") if a.psi_prefix else []
    spec_pts = read_tsv(a.psi_prefix + "_specimen_points.tsv") if a.psi_prefix else []
    div_o = (div_sum["origin"]["latitude"], div_sum["origin"]["longitude"]) if div_sum and "origin" in div_sum else None
    origin = psi_o or div_o
    # a best-fitting point is a location only inside the search grid (and, for the cline, if it beats chance); otherwise it
    # must not read as an answer: no "nearest population", no marker on the map
    psi_edge = bool(psi_o and psi_sum["origin"].get("on_grid_edge"))
    div_edge = bool(div_o and div_sum["origin"].get("on_grid_edge"))
    div_weak = bool(div_o and cline_is_weak(div_sum.get("origin_uncertainty")))
    psi_loc = None if psi_edge else psi_o
    div_loc = None if div_edge or div_weak else div_o
    no_place = "none (not a location)"

    figs = []
    if psi_o:
        figs.append((f"ψ/TDOA origin surface over {', '.join(coords_o)} with bootstrap replicates"
                     + ("" if psi_loc else ". The best point lies on the edge of the search: a direction, not a location"),
                     fig_psi_surface(psi_grid, psi_boot, coords_o, psi_o, div_loc, a.outdir, located=bool(psi_loc))))
    if psi_pairs:
        figs.append(("Pairwise ψ matrix — all populations (direction of spread; independent of geography)",
                     fig_psi_heatmap(psi_pairs, a.outdir)))
    if psi_sum and psi_sum.get("specimen") and spec_grid:
        figs.append(("Per-specimen ψ/TDOA origin surface (each specimen at its own coordinates)",
                     fig_specimen_surface(spec_grid, spec_boot, spec_pts, psi_sum["specimen"]["origin"], a.outdir)))
    if div_rows:
        figs.append(("Diversity and Tajima's D by population", fig_div_stats(div_rows, a.outdir)))
    if div_rows and origin:
        figs.append(("Diversity versus distance from the " + ("inferred origin" if (psi_loc if psi_o else div_loc) else
                     "best-fitting point, which is not a supported location (see the caveats)"),
                     fig_cline([r for r in div_rows if r["population"] in coords_o], coords, origin, a.outdir,
                               ("ψ" if psi_o else "diversity-cline") + (" origin" if (psi_loc if psi_o else div_loc) else
                                                                        " best-fitting point"),
                               (div_sum or {}).get("cline_statistic", "He_snp_mean"))))
    if rank_rows:
        figs.append(("GADMA topology support", fig_topologies(rank_rows, a.outdir)))
    for sid, run in best.items():
        c = cis.get(run.get("run_id") or f"{run['set_id']}__{run['order_id']}")
        if c and c.get("parameters"):
            figs.append((f"{sid}: 95% confidence intervals for the best model (Godambe)",
                         fig_ci(c, f"{sid} best model {run.get('newick', '').rstrip(';')}: 95% CIs", a.outdir, f"ci_{sid}")))
    if adm and adm["Q"]:
        figs.append(("ADMIXTURE ancestry proportions", fig_admixture(adm, popmap, a.outdir)))
        figs.append(("ADMIXTURE cross-validation error", fig_admixture_cv(adm, a.outdir)))
    if f3o:
        figs.append(("Outgroup f3 (shared drift)", fig_outgroup_f3(f3o, a.outdir)))
    if tbest:
        figs.append((f"TreeMix graph (m = {tbest['m']})", fig_treemix(tbest, a.outdir)))
    if intro and intro.get("fig"):
        figs.append(("Sample tree for counting introductions (neighbour joining on allele-sharing distance, rooted "
                     "on the outgroup; node labels: % of block-bootstrap trees)", intro["fig"]))
    for sid, p in (fig_spread(best, coords, psi_loc or div_loc, a.outdir, div_rows, set(coords_o)) if coords else {}).items():
        figs.append((f"Inferred spread — {sid}", p))
    for sid, run in best.items():
        for suffix, title in ((".marginal_fit.png", "observed vs model SFS per population"),
                              (".residuals.png", "joint SFS: data, model and Anscombe residuals")):
            cand = find_run_png(run, suffix)
            if cand:
                figs.append((f"{sid} best model — {title}", cand[0]))
        if run.get("repeat_traces"):
            figs.append((f"{sid} best fit — GADMA repeats: best log-likelihood so far over time (do the repeats "
                         "reach the same plateau?)", fig_traces(run, a.outdir)))
        for suffix, title in ((".tubes.png", "demes diagram"), (".gadma_model.png", "GADMA model plot")):
            cand = find_run_png(run, suffix)
            if cand:
                figs.append((f"{sid} best model — {title}", cand[0]))

    sens = None
    if a.qc_dir:
        sj = glob.glob(os.path.join(a.qc_dir, "**", "sensitivity_summary.json"), recursive=True)
        if sj:
            sens = {"summary": load_json(sj[0]),
                    "pops": read_tsv(sj[0].replace("_summary.json", "_populations.tsv")),
                    "psi": read_tsv(sj[0].replace("_summary.json", "_psi.tsv")),
                    "samples": read_tsv(sj[0].replace("_summary.json", "_samples.tsv")),
                    "specimens": read_tsv(sj[0].replace("_summary.json", "_specimens.tsv"))}
            if sens["samples"]:
                figs.insert(0, ("DNA-damage proxy by collection year",
                                fig_damage(sens["samples"], a.outdir, sens["summary"].get("threshold_year", 1950))))

    # origin table + verdict
    origin_rows, verdict = [], Verdicts()
    qc = load_qc(a.qc_dir)
    if qc and qc["summary"]:
        qs = qc["summary"]
        verdict.append(f"QC: {qs.get('samples_kept')} of {qs.get('samples_in_vcf')} samples and "
                       f"{qs.get('sites_after_site_filters')} sites passed site/sample filters"
                       + (f"; {len(qs.get('warnings', []))} QC warning(s) — see Data QC." if qs.get('warnings') else "."), kind="note")
        if qs.get("old_removed"):
            verdict.append(f"{len(qs['old_removed'])} of {qs.get('old_specimens')} specimen(s) collected before "
                           f"{qs.get('old_year', 1950)} were removed by the sample QC: "
                           + ", ".join(f"{o['sample']} ({o['year']}, {o['reason']})" for o in qs["old_removed"][:6])
                           + ". The temporal signal rests on the old specimens that remain.", kind="caveat")
    if qc and qc.get("mapping"):
        ms = qc["mapping"]["summary"]
        md = ms.get("median_depth")
        verdict.append(f"Variant calling: {ms.get('n_samples')} samples ({ms.get('n_historical', 0)} historical) mapped "
                       f"and joint-genotyped with GATK4" + (f"; median depth {md:.1f}x" if md is not None else "")
                       + ".", kind="note")
        verdict.extend(ms.get("warnings", []), kind="caveat")
    if psi_sum:
        mp = psi_sum["mean_signed_psi"]
        verdict.append("ψ across all populations (direction only; does not assume spread over land) orders them "
                       f"from nearest to farthest from the source: {', '.join(mp.keys())}.", kind="answer")
        sp = psi_sum.get("specimen")
        if sp:
            so = sp["origin"]
            verdict.append(f"Per-specimen ψ/TDOA ({sp['n_specimens']} specimens) "
                           + ("does not place the origin: its best point is " if so.get("on_grid_edge") else "places the origin at ") +
                           f"{so['latitude']:.2f}, {so['longitude']:.2f}; specimens nearest it: "
                           f"{', '.join(sp['closest_to_origin'])}."
                           + (" The point is on the edge of the search grid: a direction, not a location." if so.get("on_grid_edge")
                              else ""), kind="caveat" if so.get("on_grid_edge") else "answer")
            origin_rows.append({"evidence": "ψ / TDOA per specimen", "latitude": round(so["latitude"], 3),
                                "longitude": round(so["longitude"], 3),
                                "nearest_population": no_place if so.get("on_grid_edge") else
                                nearest_pop((so["latitude"], so["longitude"]), coords_o),
                                "95% CI lat": origin_ci_cells(sp.get("bootstrap_origin_95ci") or {}, so.get("on_grid_edge"))[0],
                                "95% CI lon": origin_ci_cells(sp.get("bootstrap_origin_95ci") or {}, so.get("on_grid_edge"))[1],
                                "fit": f"SSR={so['ssr']:.3g}"})
    if psi_o:
        ci = psi_sum.get("bootstrap_origin_95ci") or {}
        po = psi_sum["origin"]
        ci_lat, ci_lon = origin_ci_cells(ci, po.get("on_grid_edge"))
        origin_rows.append({"evidence": "ψ / TDOA", "latitude": round(psi_o[0], 3), "longitude": round(psi_o[1], 3),
                            "nearest_population": nearest_pop(psi_o, coords_o) if psi_loc else no_place,
                            "95% CI lat": ci_lat, "95% CI lon": ci_lon,
                            "fit": f"SSR={po['ssr']:.3g}", "reading": "direction only" if po.get("on_grid_edge")
                            else "location", "grid_margin_deg": po.get("grid_margin_used", "")})
        if po.get("on_grid_edge"):
            verdict.append(f"ψ/TDOA over {', '.join(coords_o)} does not place the origin: its best point "
                           f"({psi_o[0]:.2f}, {psi_o[1]:.2f}) lies on the edge of the search grid"
                           + (f" even after widening it {po['grid_widenings']} time(s) to a {po['grid_margin_used']:g}° "
                              "margin" if po.get("grid_widenings") else "")
                           + ". The origin is only constrained to one side (typical when populations are sampled "
                           "along a line, or the origin is outside the sampled range), so the point is a direction, "
                           "not a location: no nearest population or bootstrap interval is given."
                           + ("" if po.get("grid_widenings") else " Raise --grid_margin_max to search further."),
                           kind="caveat")
        elif po.get("grid_widenings"):
            verdict.append(f"The ψ/TDOA optimum lay on the edge of the first search grid; widening the margin to "
                           f"{po['grid_margin_used']:g}° brought it inside.", kind="note")
        if psi_loc:
            verdict.append(f"ψ/TDOA over {', '.join(coords_o)} places the origin of spread at "
                           f"{psi_o[0]:.2f}, {psi_o[1]:.2f} (nearest: {nearest_pop(psi_o, coords_o)}).", kind="answer")
    if div_o:
        o = div_sum["origin"]
        dci = ((div_sum.get("origin_uncertainty") or {}).get("bootstrap_origin_95ci")) or {}
        d_lat, d_lon = origin_ci_cells(dci, o.get("on_grid_edge"))
        origin_rows.append({"evidence": "diversity cline", "latitude": round(div_o[0], 3), "longitude": round(div_o[1], 3),
                            "nearest_population": nearest_pop(div_o, coords_o) if div_loc else no_place,
                            "95% CI lat": d_lat, "95% CI lon": d_lon,
                            "fit": f"r={o['r']:.2f}, R²={o['r2']:.2f}", "reading": "direction only" if div_edge
                            else "not supported" if div_weak else "location", "grid_margin_deg": o.get("grid_margin_used", "")})
        stat_txt = ((" (diversity measured as π per callable bp, which counts invariant sites"
                     + ("; refined populations divided by their original region's callable bp"
                        if div_sum.get("cline_statistic_note") else "") + ")")
                    if div_sum.get("cline_statistic") == "pi_per_callable_bp" else "")
        if div_loc:
            verdict.append(f"Diversity declines with distance from {div_o[0]:.2f}, {div_o[1]:.2f} "
                           f"(r = {o['r']:.2f}){stat_txt}; {'consistent with' if o['r'] < -0.5 else 'only weak support for'} "
                           f"a serial-founder expansion.", kind="answer")
        else:
            why = []
            if div_edge:
                why.append("that point lies on the edge of the search grid"
                           + (f", even after widening it to a {o['grid_margin_used']:g}° margin" if o.get("grid_widenings") else "")
                           + ", so at most it gives a direction (common with linear sampling)")
            if div_weak:
                why.append("the checks below do not support it")
            verdict.append(f"The diversity cline does not place the origin: diversity declines best with distance from "
                           f"{div_o[0]:.2f}, {div_o[1]:.2f} (r = {o['r']:.2f}){stat_txt}, but " + " and ".join(why) + ".",
                           kind="caveat")
        cu = (div_sum or {}).get("origin_uncertainty") or {}
        if cu:
            parts = []
            if cu.get("permutation_p") is not None:
                parts.append(f"permutation test p = {cu['permutation_p']:.3g} over {cu['permutations']} "
                             f"{'(all) ' if cu.get('permutation_exhaustive') else 'random '}orderings of the populations' "
                             f"diversity (smallest possible {cu['permutation_min_p']:.2g})")
            if cu.get("bootstrap_replicates"):
                parts.append(f"block bootstrap: origin within {cu['bootstrap_distance_km_95']:,.0f} km of the estimate "
                             f"in 95% of {cu['bootstrap_replicates']} replicates, nearest to the same population in "
                             f"{cu['bootstrap_support_nearest']:.0%}")
            loo = cu.get("leave_one_out") or []
            if loo:
                worst = max(loo, key=lambda x: x["shift_km"])
                parts.append(f"leaving one population out moves it by up to {worst['shift_km']:,.0f} km "
                             f"(without {worst['left_out']}; then nearest {worst['nearest_population']})")
            verdict.append("Diversity-cline origin: " + "; ".join(parts) + "."
                           + (" The cline does not place the origin robustly: with few populations a strong r is easy "
                              "to find somewhere on the grid, so treat this origin as weak evidence." if div_weak else ""),
                           kind="answer" if div_loc else "caveat")
        if psi_loc and div_loc:
            verdict.append(f"The two origin estimates are {haversine(*psi_o, *div_o):.0f} km apart.", kind="answer")
    origin_nearest = {}
    if psi_loc:
        origin_nearest["ψ/TDOA"] = nearest_pop(psi_o, coords_o)
    if div_loc:
        origin_nearest["diversity cline"] = nearest_pop(div_o, coords_o)
    gq = qc.get("genotype") if qc else None
    mixq = load_json(glob.glob(os.path.join(a.qc_dir, "**", "mixture_qc_summary.json"), recursive=True)[0]) \
        if a.qc_dir and glob.glob(os.path.join(a.qc_dir, "**", "mixture_qc_summary.json"), recursive=True) else None
    if mixq and mixq.get("excluded"):
        verdict.append(f"Excluded before analysis as mixed/contaminated (--exclude_mixed): {', '.join(mixq['excluded'])}. "
                       "They are absent from the SFS, ψ, the cline and GADMA of this run.", kind="caveat")
    elif mixq and mixq.get("mixed_samples") and not (gq and gq["summary"].get("mixed_samples")):
        verdict.append(f"Flagged as mixed/contaminated in the sample QC: {', '.join(mixq['mixed_samples'])} "
                       "(kept; rerun with --exclude_mixed to leave them out).", kind="caveat")
    verdict.extend(genotype_qc_notes(gq, div_rows, origin_nearest, (div_sum or {}).get("cline_statistic", "He_snp_mean")), kind="caveat")
    if gq:   # diversity per callable bp alongside the per-SNP statistics
        pb = gq["summary"].get("diversity_per_bp") or {}
        for r_ in div_rows:
            v = pb.get(r_["population"])
            r_["pi_per_callable_bp"] = f"{v:.4g}" if v is not None else ""
    for k_, n_ in dict.fromkeys(map(tuple, diyabc_origin["findings"] + diyabc["findings"] + haplotype["findings"])):
        verdict.append(n_, kind=k_)
    for n_, k_ in tree_check_notes(tree_checks, summaries, best, status):
        verdict.append(n_, kind=k_)
    for sid, run in best.items():
        if status.get(sid):
            # no topology, model-test, founder or origin reading until the optimum is reproduced
            rc_ = run.get("repeat_convergence") or {}
            gap = (cis.get(run.get("run_id") or "") or {}).get("refit", {}).get("loglik_improvement")
            verdict.append(
                f"{sid}: NOT INTERPRETED — " + "; ".join(status[sid]) + ". Its topology ranking, model tests, "
                "founder sizes and split times are listed in the tables as raw fit output only, not as findings"
                + (f" (re-optimisation moved the best fit by {gap:.0f} logL, more than many topology differences)"
                   if gap and gap > 1 else "")
                + f". Rerun with more repeats (--gadma_repeats, now {rc_.get('n_repeats', '?')}) or longer runs "
                  "(--gadma_stuck_generations) until the repeats agree.", kind="caveat")
            continue
        rr = [r for r in rank_rows if r["set_id"] == sid]
        sup = ""
        unconverged = any(r.get("converged") == "NO" for r in rr)
        if len(rr) > 1 and rr[1].get("delta_score") is not None:
            d = rr[1]["delta_score"]
            alt = rr[1]["newick"] + ("" if rr[1]["model_id"] == rr[0]["model_id"] else f" [{rr[1]['model_id']}]")
            lvl = support(d) + (" support" if d > 4 else "")
            sup = (f" (Δ{crit_short(rr[0]['criterion'])} to next fit, {alt}, = {d:.1f}: "
                   + (f"provisional — {lvl} if the fits converge" if unconverged else lvl) + ")")
        if len({r["ancestral_lineage"] for r in rr}) == 1 and len(run.get("population_order") or []) > 2:
            sup += " (the only tree fitted)"
        extra = []
        rc = run.get("repeat_convergence")
        n_best = rc.get("n_at_best", rc.get("n_within_1pct", 0)) if rc else 0
        if rc and rc["n_repeats"] > 1 and n_best < 2:
            extra.append(f"Only {n_best} of {rc['n_repeats']} GADMA repeats reached the best likelihood "
                         f"(next best is {rc['gap_to_second']:.1f} logL lower): the optimum is not reproduced — "
                         "increase --gadma_repeats or run longer before trusting this model.")
        if unconverged:
            extra.append("WARNING: " + ", ".join(r["run_id"] or r["order_id"] for r in rr if r.get("converged") == "NO")
                         + " did not converge (not at a likelihood optimum).")
        verdict.append(f"{sid}: best fit is topology {run.get('newick', 'NA').rstrip(';')} under model "
                       f"{run.get('model_id', 'default')} (structure {run.get('final_structure')}, migration "
                       f"{'off' if run.get('no_migrations') else 'on'}), with {run['ancestral_lineage']} "
                       f"as the first-diverging lineage{sup}. (First-diverging is not the same as the origin: an origin in either "
                       f"lineage can give this topology. The origin comes from ψ, the cline and where the founder "
                       f"bottlenecks are.)" + "".join(" " + e for e in extra), kind="answer")
        for t in [t for t in mtests if t["set_id"] == sid]:
            if t["test"] in ("model test", "size-change test", "migration test"):
                what = {"size-change test": "extra size-change epochs (bottleneck / growth)",
                        "migration test": "migration", "model test": "the more complex model"}[t["test"]]
                if t["delta"] > 4:
                    msg = f"{t['support_for_best']} support for {t['best_model']}"
                    if unconverged:
                        msg = "provisional — " + msg + " once the fits converge"
                else:
                    msg = (f"not distinguishable — prefer the simpler model, {t['simpler_model']}; "
                           f"the data do not justify {what}")
                verdict.append(f"{sid}: {t['test']} — {t['best_model']} vs {t['alternative']} on the best topology: "
                               f"Δ = {t['delta']:.1f} ({msg}).", kind="answer")
            elif t["test"] == "topology_under_model" and t["delta"] is not None:
                pass
            elif t["test"] == "founder" and t["delta"] is not None and t["delta"] < 1:
                if t.get("grew") is False:
                    verdict.append(f"{sid}: {t['alternative']} is smaller than its source ({t['delta'] * 100:.1f}% of its size) "
                                   "but does not grow after it splits off in this model, so this is a small population, "
                                   "not evidence of a founding bottleneck. A founder event needs a model in which its "
                                   "size can change after the split (e.g. --model_structures 1,2,2) and a size-change "
                                   "test that supports it.", kind="note")
                else:
                    sup = t.get("support_for_best", "")
                    verdict.append(f"{sid}: founder event {t['alternative']}: founding size {t['delta'] * 100:.1f}% of the "
                                   "source population"
                                   + (f", growing {t['growth_after_founding']:.1f}-fold since" if t.get("growth_after_founding") else "")
                                   + (f" — {sup}" if sup.startswith(("size change supported", "not supported")) else
                                      " (a bottleneck if well below 100% and supported by the founder test; "
                                      f"{sup})")
                                   + ("" if not t.get("at_bound") else f"; {t['at_bound']}, so the value is not estimated")
                                   + ".", kind="answer")
        topo_by_model = {}
        for r in rr:
            topo_by_model.setdefault(r["model_id"], r["newick"])
        if len(set(topo_by_model.values())) > 1:
            verdict.append(f"{sid}: the preferred topology changes with the model ("
                           + "; ".join(f"{m}: {t}" for m, t in topo_by_model.items())
                           + ") — topology conclusions depend on model choice.", kind="caveat")
        elif len(topo_by_model) > 1:
            verdict.append(f"{sid}: the same topology is preferred under every model fitted — robust to model choice.", kind="answer")
        if (psi_loc or div_loc) and all(p in coords_o for p in run["population_order"]):
            near = nearest_pop(psi_loc or div_loc, {p: coords[p] for p in run["population_order"] if p in coords})
            agree = near == run["ancestral_lineage"]
            verdict.append(f"{sid}: of the modelled populations, the one closest to the geographic origin is {near} — "
                           + ("the same as GADMA's first-diverging lineage." if agree else
                              "not GADMA's first-diverging lineage. This is not a contradiction: a population can be "
                              "the source while another lineage split off first. Weigh ψ, the cline and the founder "
                              "bottlenecks for the origin."), kind="answer")
    insufficient = sorted({k for k, c in cis.items() if c and c.get("bootstrap_sufficient") is False})
    if insufficient:
        verdict.append(f"Too few bootstrap spectra for the number of model parameters in {len(insufficient)} fit(s) "
                       "(need >= 3x the parameters): CIs there are unstable — rerun with a larger --n_bootstrap "
                       "(200 recommended for 1,2,2 models).", kind="caveat")
    for sid, run in best_ok.items():
        c = cis.get(run.get("run_id") or f"{run['set_id']}__{run['order_id']}")
        if c and c.get("parameters"):
            pr = [r for r in c["parameters"] if np.isfinite(r.get("ci_fold_width", np.nan))]
            poor = [r["description"] for r in pr if r["ci_fold_width"] > 10]
            ts = [r for r in pr if r["kind"] == "time"]
            if ts:
                verdict.append(f"{sid}: split/epoch times with 95% CI — " + "; ".join(
                    f"{r['description'].split(';')[0]}: {_point(r):.3g} "
                    f"[{r['ci95_low']:.3g}–{r['ci95_high']:.3g}]"
                    for r in ts[:3]) + f" ({c.get('time_units', '')}).", kind="answer")
            if poor:
                verdict.append(f"{sid}: {len(poor)} of {len(pr)} parameters are poorly constrained (CI > 10-fold): "
                               + ", ".join(poor[:4]) + ("…" if len(poor) > 4 else "") + ".", kind="caveat")
    pilot_rows, pilot_notes = ([], [])
    if a.pilot:
        pilot_rows, pilot_notes = pilot_summary(summaries, cis, a.pilot_full_fits, a.max_cpus,
                                                 a.stuck_generations or 100)
        write_tsv(os.path.join(a.outdir, "pilot_summary.tsv"), pilot_rows)
        merged = Verdicts()
        merged.extend(["PILOT RUN — " + n for n in pilot_notes], kind="answer")   # the pilot's findings lead
        for i, v in enumerate(verdict):
            merged.append(v, verdict.kinds.get(i))
        verdict = merged
    fit_rows, fit_notes = fit_quality(best) if best else ([], [])
    write_tsv(os.path.join(a.outdir, "goodness_of_fit.tsv"), fit_rows)
    verdict.extend(fit_notes)
    rpa_rows, rpa_notes = repeat_agreement(best) if best else ([], [])
    write_tsv(os.path.join(a.outdir, "repeat_parameters.tsv"), rpa_rows)
    verdict.extend(rpa_notes)
    verdict.extend(ci_method_notes(best, cis) if best else [], kind="caveat")
    clon = load_clonality(a.qc_dir)
    verdict.extend(clonality_notes(clon, mtests))
    if qc and qc["summary"]:
        verdict.extend(relatedness_notes(qc["summary"], mtests), kind="caveat")
    pc_rows, pc_notes, pc_html = population_changes(a.population_refinement, qc)
    for n_, k_ in pc_notes:
        verdict.append(n_, kind=k_)
    if pc_rows:
        write_tsv(os.path.join(a.outdir, "population_refinement.tsv"), pc_rows)
    if clon and clon.get("populations"):
        write_tsv(os.path.join(a.outdir, "clonality_rbard.tsv"),
                  [{k: v for k, v in r.items()} for r in clon["populations"]])
        cf = fig_clonality(clon, a.outdir)
        if cf:
            figs.append(("Multilocus LD per population (r̄d between unlinked loci): clonality, selfing or substructure "
                         "above ~0.05", cf))
    tl_rows = split_timeline(best, cis)[0] if best else []
    # cross-set comparisons only between interpreted sets
    tl_checks = split_timeline(best_ok, cis)[1] if best_ok else []
    for r_ in tl_rows:
        r_["interpreted"] = "yes" if not status.get(r_["set_id"]) else "no (fit not converged)"
    import datetime as _dt
    samp_year, samp_note = a.sampling_year, ""
    if not samp_year:
        yrs = sorted(int(r["year"]) for r in ((qc or {}).get("samples") or [])
                     if str(r.get("year", "")).isdigit() and r.get("status") == "keep")
        if yrs:
            samp_year = yrs[len(yrs) // 2]
            samp_note = (f"Dates count back from {samp_year}, the median collection year of the analysed specimens "
                         f"({yrs[0]}–{yrs[-1]}); set --sampling_year to change it.")
        else:
            samp_year = _dt.date.today().year
            samp_note = (f"Dates count back from {samp_year} (no collection years available); set --sampling_year "
                         "to your specimens' median collection year.")
    museum, museum_notes = load_museum_bias(a.ci_dir)
    dkw, rate_notes, ts_rows = choose_dating_rate(a)
    a.dating_kw = dkw
    for n_, k_ in rate_notes:
        verdict.append(n_, kind=k_)
    if ts_rows:
        write_tsv(os.path.join(a.outdir, "temporal_signal.tsv"), ts_rows)
    tl_ok = [r_ for r_ in tl_rows if r_["interpreted"] == "yes"]
    tl_no = [r_ for r_ in tl_rows if r_["interpreted"] != "yes"]
    dating_notes = date_splits(tl_ok, a.mutation_rate, sampling_year=samp_year, threshold_year=a.threshold_year,
                               sampling_note=samp_note, museum=museum, **dkw)
    # unconverged sets: dates still go into split_timeline.tsv (marked interpreted = no), but no verdict lines
    date_splits(tl_no, a.mutation_rate, sampling_year=samp_year, threshold_year=a.threshold_year,
                sampling_note=samp_note, museum=museum, **dkw)
    for n_, k_ in museum_notes:
        verdict.append(n_, kind=k_)
    verdict.extend(dating_notes)
    if tl_no and not tl_ok:
        verdict.append("No split is dated in this summary: no population set has a converged fit (see the NOT "
                       "INTERPRETED lines). The raw dates are in split_timeline.tsv, marked interpreted = no.",
                       kind="caveat")
        if samp_note and a.mutation_rate:
            verdict.append(samp_note, kind="note")
    write_tsv(os.path.join(a.outdir, "split_timeline.tsv"), tl_rows)
    lin_rows, lin_notes = lineage_dates(a.lineage_dir, intro, a, samp_year)
    for n_, k_ in lin_notes:
        verdict.append(n_, kind=k_)
    write_tsv(os.path.join(a.outdir, "lineage_dates.tsv"), lin_rows)
    write_tsv(os.path.join(a.outdir, "split_timeline_checks.tsv"), tl_checks)
    # do the sets' best topologies fit into one rooted tree (and their times into its nesting)?
    trio_rows, trio_sum, trio_order = [], {}, []
    trio_why = ""
    if len(best_ok) > 1:
        sets_in = []
        for sid, run in best_ok.items():
            rr = sorted([r for r in rank_rows if r["set_id"] == sid], key=lambda r: r["rank"])
            alt = next((r for r in rr if r["newick"] != run.get("newick") and r.get("delta_score") is not None), None)
            sets_in.append({"set_id": sid, "newick": run.get("newick", ""),
                            "support": float(alt["delta_score"]) if alt else None})
        trio_rows, trio_sum, trio_order = tcons.check(sets_in, tl_ok)
        if trio_sum.get("n_triplets"):
            verdict.append("Cross-set consistency: " + trio_sum["verdict"]
                           + (f" (only the {len(best_ok)} of {len(best)} sets with converged fits are compared)"
                              if len(best_ok) < len(best) else ""), kind="answer")
        if not trio_order:
            trio_why = ("the best topologies do not combine into one rooted tree, so there is no nesting to "
                        "check the times against" if trio_sum.get("compatible") is False else
                        "no pair of comparable divergence times from different sets shares a nesting in the "
                        "combined tree")
    elif len(best) > 1:
        trio_why = (f"{len(best_ok)} of {len(best)} population sets have converged fits; the cross-set checks "
                    "need at least two")
        verdict.append("Cross-set consistency not checked: " + trio_why + ".", kind="caveat")
    elif best:
        trio_why = "a single population set: nothing to compare across sets"
    write_tsv(os.path.join(a.outdir, "trio_consistency.tsv"), trio_rows)
    # an empty table says why rather than being an empty file
    write_tsv(os.path.join(a.outdir, "trio_time_order.tsv"), trio_order or (
        [{"younger_pair": "", "younger_set": "", "younger_time": "", "older_pair": "", "older_set": "",
          "older_time": "", "status": "not checked: " + trio_why}] if trio_why else []))
    if len({r["set_id"] for r in tl_ok}) > 1:
        figs.append(("Divergence times of population pairs in the best fit of each set with a converged fit "
                     "(bars: 95% CI)", fig_timeline(tl_ok, a.outdir)))
    for c_ in tl_checks:
        verdict.append(f"Divergence {c_['pair'].replace('|', '–')} fitted in sets {c_['sets']}: {c_['verdict']}.", kind="answer")
    abs_runs = [r for r in best.values() if r.get("units_mode") == "absolute" and r.get("genome_callable_length")]
    if abs_runs:
        r0 = abs_runs[0]
        sub = r0.get("sfs_snp_subsample", 1.0) or 1.0
        qs = r0.get("site_quality_snp_survival")
        if qs and r0.get("site_quality_scaling_applied"):
            sub = sub / qs     # the thinning / transversions-only part
        verdict.append(f"Absolute units: genome-wide callable length {r0['genome_callable_length']:,} bp"
                       + (" (from the GVCFs)" if r0.get("callable_length_source") == "gvcf" else " (--callable_length)")
                       + ", scaled for each fit by its spectrum's site fraction"
                       + (f" and by {sub:.3g}, the share of SNPs kept by thinning/transversions-only (they drop SNPs, "
                          "not invariant sites)" if sub < 0.999 else "") + ".", kind="note")
        if qs and qs < 0.999:
            lost = 1 - qs
            if r0.get("site_quality_scaling_applied"):
                verdict.append(f"The site-quality filters (QUAL / GATK hard filters) removed {lost:.1%} of SNPs and no invariant "
                               f"sites; the callable length was scaled by {qs:.3f} to match (--scale_length_by_site_filters). "
                               "If many removed SNPs were false, sizes and split times are now slightly too large.", kind="note")
            else:
                verdict.append(f"The site-quality filters (QUAL / GATK hard filters) removed {lost:.1%} of SNPs but no invariant "
                               f"sites. If those SNPs were real, population sizes and split times are up to {lost:.1%} too small "
                               "(dates too recent, i.e. biased toward a recent split); "
                               "--scale_length_by_site_filters corrects for it.",
                               kind="caveat" if lost >= 0.05 else "note")
    if tl_rows and not all(r["comparable"] for r in tl_rows):
        verdict.append("Times are not on one scale across population sets (a single --sequence_length was given); "
                       "use --callable_length (or no mutation rate) to make them comparable.", kind="caveat")
    if adm and adm.get("best_K"):
        verdict.append(f"ADMIXTURE: lowest cross-validation error at K = {adm['best_K']}.", kind="answer")
    sig3 = [r for r in f3a if r.get("z") not in ("", "nan") and float(r["z"]) < -3]
    if f3a:
        verdict.append("Admixture f3: " + ("; ".join(f"{r['target']} = mix of {r['source_1']} & {r['source_2']} (z = {float(r['z']):.1f})"
                                                    for r in sig3[:4]) if sig3 else "no population shows significant admixture (all z > -3)") + ".", kind="answer")
    for v_, k_ in introduction_verdicts(intro):
        verdict.append(v_, kind=k_)
    if tbest:
        ve = tbest.get("variance_explained")
        mig = "; ".join(f"{m_['from']} → {m_['to']} (w = {m_['weight']:.2f}"
                        + (f", p = {m_['p_value']:.2g})" if m_.get("p_value") is not None else ")")
                        for m_ in tbest["migrations"])
        verdict.append(f"TreeMix: m = {tbest['m']} migration edge(s) chosen"
                       + (f" ({ve * 100:.2f}% variance explained)" if ve is not None else "")
                       + (f": {mig}." if mig else "; a tree alone fits."), kind="answer")
    tdv = [(r["population"], float(r["tajimas_D"])) for r in div_rows
           if r.get("tajimas_D") not in (None, "", "nan")]
    if len(tdv) >= 2:
        tdv.sort(key=lambda x: -x[1])
        verdict.append("Tajima's D (higher = loss of rare variants, as after a recent bottleneck): "
                       + ", ".join(f"{p} {d:+.2f}" for p, d in tdv)
                       + ". Compare populations relative to each other; damage, pooling and small samples all shift D.", kind="note")
    if sens and sens["summary"]:
        ss = sens["summary"]
        verdict.append(f"Old-specimen sensitivity (collected before {ss.get('threshold_year')}; {ss.get('n_old')} specimens): "
                       + ss.get("conclusion", ""))
        for f in ss.get("flags", [])[:6]:
            verdict.append("  · " + f)
    if not verdict:
        verdict.append("No results to summarise — check upstream process logs.", kind="caveat")
    write_tsv(os.path.join(a.outdir, "origin_estimates.tsv"), origin_rows)

    # map payload
    he = {r["population"]: r["He_snp_mean"] for r in div_rows}
    hv = [float(v) for v in he.values() if v not in ("nan", "")]
    def rad(p):
        try:
            v = float(he[p])
            return 5 + 9 * ((v - min(hv)) / (max(hv) - min(hv)) if max(hv) > min(hv) else 0.5)
        except (KeyError, ValueError):
            return 7
    arrows = []
    palette = ["#0f766e", "#7c3aed", "#b45309", "#be185d"]
    for k, (sid, run) in enumerate(best.items()):
        use_o = (psi_loc or div_loc) if all(p in coords_o for p in run["population_order"]) else None
        loc = place_demes(run, coords, use_o)
        for s in run.get("splits", []):
            for an in s["ancestors"]:
                if an in loc and s["child"] in loc:
                    arrows.append({"from": loc[an], "to": loc[s["child"]], "color": palette[k % 4],
                                   "label": f"{sid}: {an} → {s['child']} at {s['time']:.3g} {run.get('time_units', '')}"})
    # grid spacing from the latitudes (longitudes may wrap at 180 between neighbouring rows)
    ulat = np.unique([float(r["latitude"]) for r in psi_grid]) if psi_grid else np.array([])
    step = float(np.min(np.diff(ulat))) if ulat.size > 1 else 0.25
    grid = [[float(r["latitude"]), float(r["longitude"]), math.log10(max(float(r["rel_ssr"]), 1.0))] for r in psi_grid]
    if grid:
        cut = np.percentile([g[2] for g in grid], 35)
        grid = [g for g in grid if g[2] <= cut]
    # Leaflet takes longitudes beyond 180: the continuous frame keeps a Pacific-spanning set in one piece
    lc = lambda x: float(PLOT_C + px(x))                    # noqa: E731
    pt = lambda q: [q[0], lc(q[1])] if q else None          # noqa: E731
    for ar in arrows:
        ar["from"], ar["to"] = pt(ar["from"]), pt(ar["to"])
    grid = [[g[0], lc(g[1]), g[2]] for g in grid]
    mapdata = {"pops": [{"name": p, "lat": c[0], "lon": lc(c[1]), "he": he.get(p, "NA"), "r": rad(p)} for p, c in coords.items()],
               "psi_origin": pt(psi_loc), "div_origin": pt(div_loc),
               "boots": [[float(b["latitude"]), lc(float(b["longitude"]))] for b in psi_boot] if psi_loc else [],
               "grid": grid, "grid_step": step, "arrows": arrows}
    dcols = [("population", "population"), ("n_samples", "samples"), ("proj_n", "chromosomes (projected)"),
             ("He_snp_mean", "He"), ("pi_per_snp", "π / SNP"), ("thetaW_per_snp", "θW / SNP"),
             ("pi_per_callable_bp", "π / callable bp"),
             ("tajimas_D", "Tajima's D"), ("in_cline", "in origin search")]
    div_html = ""
    if div_rows:
        def fmt(v):
            try:
                return f"{float(v):.4g}"
            except ValueError:
                return v
        body = "".join("<tr>" + "".join(f"<td>{html.escape(fmt(r.get(k, '')))}</td>" for k, _ in dcols) + "</tr>"
                       for r in div_rows)
        div_html = ("<h2>Diversity and bottleneck statistics</h2><div class=\"card scroll\"><table><thead><tr>"
                    + "".join(f"<th>{h}</th>" for _, h in dcols) + f"</tr></thead><tbody>{body}</tbody></table></div>")
    struct_html = ""
    if f3a or f4 or tmx:
        struct_html = "<h2>Population structure and admixture</h2>"
        struct_html += table("Admixture f3 (most negative first; z < -3 = admixed target)", f3a,
                             ["target", "source_1", "source_2", "f3", "se", "z"], 15)
        f4o = [r for r in f4 if r.get("reading")]
        struct_html += table("f4 / D tests rooted on the outgroup (largest |z| first)", f4o or f4,
                             ["W", "X", "Y", "Z", "f4", "z", "D", "D_z", "reading"], 15)
        struct_html += table("TreeMix models", [{"m": m_["m"], "loglik": m_["loglik"],
                                                 "variance_explained": m_["variance_explained"]} for m_ in tmx],
                             ["m", "loglik", "variance_explained"])
    if intro and intro.get("regions"):
        struct_html += ("<h2>Separate introductions: lineages per region</h2><p class=\"sub\">"
                        + html.escape(intro["summary"].get("rule", "")) + ". <i>clades</i> = maximal clades of the "
                        "sample tree holding only that region's samples: one fits a single introduction; k need at least "
                        "k introductions if lineages never moved back out. For the region of origin, several clades "
                        "mean several old lineages, not introductions. Samples of one region whose closest other "
                        "region differs point to introductions from different sources.</p>")
        struct_html += table("Lineages per region", intro["regions"],
                             ["region", "snp_set", "n_samples", "clades", "p_clades_ge2", "split_support", "evidence",
                              "split_clade"], 40)
        struct_html += table("Clades of each region on the sample tree", intro["clades"],
                             ["region", "n", "support", "samples"], 60)
        src_cols = ["sample", "region", "closest_other_region", "next_other_region", "z_vs_next", "z_other_vs_own",
                    "closer_to_other_region"]
        if lin_rows:
            struct_html += table("Dating each lineage: two-population GADMA fit against its source (split = the "
                                 "introduction, or earlier if the true source was not sampled), and the oldest "
                                 "collection year of its specimens (it cannot have arrived later)", lin_rows,
                                 ["lineage", "source", "n_samples", "fitted", "split_time", "ci95_low", "ci95_high",
                                  "time_units", "years_median", "calendar_from", "calendar_to", "p_after_threshold",
                                  "oldest_year", "oldest_sample", "check", "fit_issues"], 40)
        struct_html += table("Closest region for each sample (outgroup f3; z by block jackknife; z_other_vs_own > 3 = "
                             "closer to another region than to its own)", intro["sources"], src_cols, 80)
    sens_html = ""
    if sens:
        sens_html = "<h2>Old-specimen sensitivity</h2>"
        sens_html += table("Populations: all specimens vs modern only (same projected sample size)", sens["pops"],
                           ["population", "n_all", "n_old", "n_modern", "proj_n", "pi_rel_change", "pi_change_z",
                            "tajimas_D_all", "tajimas_D_modern", "tajimas_D_change", "tajimas_D_change_se",
                            "tajimas_D_change_z"], 40)
        if sens.get("specimens"):
            sens_html += table("Per-specimen ψ on all SNPs vs transversions (|z| > 3 for an old specimen = damage signal)",
                               sorted(sens["specimens"], key=lambda r: r.get("damage_flag") != "True"),
                               ["sample", "population", "year", "old", "mean_psi_all_snps", "mean_psi_transversions",
                                "transition_shift", "shift_z_vs_modern", "damage_flag"], 40)
        sens_html += table("ψ with and without old specimens (pairs whose direction or significance changes are flagged)",
                           sorted(sens["psi"], key=lambda r: r.get("change", "") == ""), 
                           ["pop_i", "pop_j", "psi_all", "z_all", "psi_modern", "z_modern", "change"], 30)
    if clon and clon.get("populations"):
        div_html += "<h3>Mating system: multilocus linkage disequilibrium (r̄d)</h3>"
        div_html += ("<p class=\"sub\">r̄d between unlinked loci (different contigs or linkage blocks) is barely affected by physical linkage; values above ~0.05 with "
                     "p ≤ 0.01 point to clonal reproduction, selfing or pooled subpopulations, which the SFS models "
                     "do not include. " + html.escape(clon.get("flag_rule", "")) + "</p>")
        div_html += table("r̄d per population", clon["populations"],
                          ["population", "n_samples", "n_loci", "n_blocks", "rbard_unlinked", "rbard_unlinked_ci95_low",
                           "rbard_unlinked_ci95_high", "p_rbard_unlinked", "rbard", "p_rbard", "flag", "note"], 60)
    model_html = ""
    if mtests:
        mt = [{**t, "delta": (f"{t['delta'] * 100:.1f}% of source" if t["test"] == "founder" else t["delta"])}
              for t in mtests]
        model_html = table("Model tests on the best topology (Δ = score of alternative − best; founder = "
                           "founding size as % of source, present_vs_source = present size / source size)", mt,
                           ["set_id", "test", "best_model", "alternative", "delta", "present_vs_source", "at_bound",
                            "lrt_p", "support_for_best"], 60)
    ci_html = model_html
    if trio_rows:
        ci_html += ("<h3>Do the population sets agree?</h3><div class=\"card\"><p>"
                    + html.escape(trio_sum.get("verdict", "")) + "</p></div>")
        ci_html += table("Rooted triplets from each set's best topology (support = Δ score to the best alternative "
                         "topology in that set)", trio_rows, list(trio_rows[0].keys()), 60)
        ci_html += table("Divergence-time order across sets vs the combined tree", trio_order,
                         list(trio_order[0].keys()) if trio_order else [], 40)
    if rpa_rows:
        ci_html += table("Do repeats at the best likelihood agree on the reported values? (fold range = max/min "
                         "across those repeats; > 1.25 = disagree)", rpa_rows,
                         ["set_id", "quantity", "kind", "fold_range", "agree", "values_by_repeat"], 60)
    if fit_rows:
        ci_html += table("Goodness of fit of each set's best model (Anscombe residuals of the SFS; "
                         "good ≤ 1% of cells beyond ±3, poor > 5%)", fit_rows, list(dict.fromkeys(k for r in fit_rows for k in r)), 30)
    if tl_rows:
        ci_html += table("Divergence times per pair of populations, best fit of each set "
                         f"({tl_rows[0]['units_mode']} units"
                         + ("; directly comparable across sets" if all(r['comparable'] for r in tl_rows) else
                            "; NOT comparable across sets") + ")", tl_rows,
                         ["pair", "set_id", "model_id", "split_time", "ci95_low", "ci95_high", "units_mode"], 60)
        ci_html += table("Same pair across sets", tl_checks, ["pair", "sets", "fold_range", "verdict"], 30)
    for sid, run in best.items():
        c = cis.get(run.get("run_id") or f"{run['set_id']}__{run['order_id']}")
        if c and c.get("parameters"):
            ci_html += table(f"{sid} — best model {run.get('newick', '')}: parameter 95% CIs "
                             f"({c.get('n_bootstrap')} bootstraps; ancestral size fixed as reference)",
                             c["parameters"], ["description", "value", "ci95_low", "ci95_high", "ci_fold_width"], 60)
    if ci_html:
        ci_html = "<h2>Model tests and parameter uncertainty</h2>" + ci_html
    if pilot_rows:
        ci_html = ("<h2>Pilot run</h2>" + table("Runtime and convergence at real settings", pilot_rows,
                   list(dict.fromkeys(k for r in pilot_rows for k in r)))
                   + "<div class=\"card\"><ul>" + "".join(f"<li>{html.escape(n)}</li>" for n in pilot_notes)
                   + "</ul></div>" + ci_html)
    tree_html = ""
    if tree_rows:
        tree_html = ("<h2>Which tree do the data support?</h2><p class=\"sub\">Read from each set's joint spectrum before "
                     "any model is fitted. The closest pair differs least (<i>difference</i>, per SNP) and shares most "
                     "derived alleles (<i>shared_derived</i>); the third population splits off first. <i>support</i> = "
                     "share of block-bootstrap spectra giving that pair. A tree is <i>clear</i> when both statistics "
                     "agree at --tree_min_support.</p>")
        tree_html += table("Tree check per population set", tree_rows,
                           ["set_id", "pair", "splits_first_if_closest", "difference", "fst", "shared_derived",
                            "support_difference", "support_shared", "closest", "status"], 90)
    build_html({"diyabc_html": diyabc_html(diyabc_origin, "diyabc_origin") + diyabc_html(diyabc), "haplotype_html": haplotype_html(haplotype), "figs": figs, "rank_rows": rank_rows, "origin_rows": origin_rows, "verdict": verdict,
                "struct_html": struct_html, "ci_html": ci_html, "sens_html": sens_html, "tree_html": tree_html,
                "run_label": a.run_label, "div_html": div_html,
                "qc_html": pc_html + qc_html(qc),
                "mapdata": mapdata}, a.outdir)
    kinds = classify_all(verdict)
    order = [k for k, _ in VERDICT_SECTIONS]
    with open(os.path.join(a.outdir, "summary_verdicts.txt"), "w") as fh:
        for k, title in VERDICT_SECTIONS:
            vs = [("⚠ " if f else "") + v for v, (kk, f) in zip(verdict, kinds) if kk == k]
            if vs:
                fh.write(f"## {title}\n" + "\n".join(vs) + "\n\n")
    write_tsv(os.path.join(a.outdir, "summary_verdicts.tsv"),
              [{"section": dict(VERDICT_SECTIONS)[k], "answer_has_caveat": "yes" if f else "", "finding": v}
               for v, (k, f) in sorted(zip(verdict, kinds), key=lambda x: order.index(x[1][0]))])   # stable sort
    print("\n".join(verdict))


if __name__ == "__main__":
    main()
