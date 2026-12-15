#!/usr/bin/env python3
"""
summarize_gadma.py — turn one GADMA output directory into a compact JSON
summary + demes YAML + plot, so runs with different population orders
(topologies) can be compared on equal footing.

The log-likelihood is recomputed from the demes graph against the same SFS
with moments (multinomial, i.e. theta optimally scaled) so every topology is
scored identically, and is cross-checked against the value GADMA reports.
"""
import argparse
import glob
import json
import os
import re
import shutil
import sys

import numpy as np

from demorigin_version import VERSION  # noqa: E402,F401  (single source of the version)


# repeats count as reaching the optimum when within max(1, REPEAT_TOL x |best logL|) of it; composite
# log-likelihoods of linked SNPs are inflated, so a fixed 1-unit window is too strict for large data
REPEAT_TOL = 0.001


def find_best_yaml(d, criterion):
    """GADMA 2.0.x writes '<name>_demes_code.py.yml' (docs show '<name>_demes_code.yml');
    demes code is only generated when Mutation rate and Sequence length are set."""
    stems = {"logLL": ["best_logLL_model"], "aic": ["best_claic_model", "best_aic_model"]}[criterion]
    for stem in stems:
        for suffix in ("_demes_code.py.yml", "_demes_code.yml"):
            hits = glob.glob(os.path.join(d, stem + suffix))
            if hits:
                return hits[0]
    hits = [h for h in glob.glob(os.path.join(d, "*demes*.yml"))]
    return sorted(hits, key=len)[0] if hits else None


ANSI = re.compile(r"\x1b\[[0-9;]*m")


def _last_table(txt, heading):
    """Rows of the last 'All best by ... models' table: (run, loglik, score)."""
    i = txt.rfind(heading)
    if i < 0:
        return []
    rows = []
    for line in txt[i:].splitlines()[2:]:
        line = ANSI.sub("", line).strip()
        if not line:
            break
        f = re.split(r"\t+|\s{2,}", line)
        m = re.match(r"(?:Run\s+)?(\S+)$", f[0])
        try:
            rows.append({"run": m.group(1) if m else f[0], "loglik": float(f[1]),
                         "score": float(f[2]) if len(f) > 2 and re.match(r"^-?[\d.eE+-]+$", f[2]) else None})
        except (ValueError, IndexError):
            continue
    return rows


def parse_log(d):
    """Parse GADMA.log (GADMA 2.0.x table format; falls back to the older block format)."""
    out = {}
    log = os.path.join(d, "GADMA.log")
    if not os.path.exists(log):
        return out
    with open(log, errors="replace") as fh:
        txt = ANSI.sub("", fh.read())
    ll_rows = _last_table(txt, "All best by log-likelihood models")
    for heading, key in (("All best by CLAIC score models", "claic"), ("All best by AIC score models", "aic")):
        rows = _last_table(txt, heading)
        if rows:
            bestr = min(rows, key=lambda r: r["score"] if r["score"] is not None else 1e300)
            out[f"{key}_model_loglik"] = bestr["loglik"]
            out[f"{key}_model_score"] = bestr["score"]
            out["score_kind"] = key.upper()
            break
    if ll_rows:
        bl = max(ll_rows, key=lambda r: r["loglik"])
        out["logLL_model_loglik"] = bl["loglik"]
        # convergence across independent GA repeats (each repeat is one row)
        lls = sorted((r["loglik"] for r in ll_rows), reverse=True)
        out["repeats"] = ll_rows
        out["repeat_convergence"] = {
            "n_repeats": len(lls),
            "best_loglik": lls[0],
            "gap_to_second": (lls[0] - lls[1]) if len(lls) > 1 else None,
            "n_within_1_logL": sum(1 for v in lls if lls[0] - v <= 1.0),
            "n_within_1pct": sum(1 for v in lls if abs(lls[0] - v) <= 0.01 * abs(lls[0])),
            # the one criterion used throughout the report: within max(1, 0.1% of |logL|) of the best
            "tolerance_logL": max(1.0, REPEAT_TOL * abs(lls[0])),
            "n_at_best": sum(1 for v in lls if lls[0] - v <= max(1.0, REPEAT_TOL * abs(lls[0]))),
        }
    if not out:  # older GADMA block format
        for label, key in (("--Best model by log likelihood--", "logLL"),
                           ("--Best model by AIC score--", "aic"),
                           ("--Best model by CLAIC score--", "claic")):
            i = txt.rfind(label)
            if i < 0:
                continue
            block = txt[i:i + 4000]
            m = re.search(r"Log likelihood:\s*(-?[\d.eE+-]+)", block)
            if m:
                out[f"{key}_model_loglik"] = float(m.group(1))
            m = re.search(r"with (?:CL)?AIC score:\s*(-?[\d.eE+-]+)", block)
            if m:
                out[f"{key}_model_score"] = float(m.group(1))
    out["hit_bounds"] = "hit their bounds" in txt[txt.rfind("All best by"):] if "All best by" in txt else False
    return out


def _segments(d, sub):
    """The repeat's log files in time order: archived segments from before each resume
    (resume_history/segment_<k>/<repeat>/, written by gadma_checkpointed.sh), then the final attempt."""
    segs = sorted(glob.glob(os.path.join(d, "resume_history", "segment_*", sub)))
    return segs + [os.path.join(d, sub)]


def _read_evals(paths):
    """(hours, logL) of every evaluation across log segments, plus the hour at which each later
    segment (a resume) starts. eval_file times restart at 0 for every optimisation stage and every
    resume; both are concatenated."""
    t_all, v_all, resumes, off = [], [], [], 0.0
    for k, rd in enumerate(paths):
        ef = os.path.join(rd, "eval_file")
        if not os.path.exists(ef):
            continue
        last = 0.0
        if k > 0 and t_all:
            resumes.append(t_all[-1])
        with open(ef, errors="replace") as fh:
            for line in fh:
                f = line.split("\t")
                try:
                    t, v = float(f[0]), float(f[1])
                except (ValueError, IndexError):
                    continue
                if t < last:              # new optimisation stage: clock restarts
                    off += last
                last = t
                if np.isfinite(v):
                    t_all.append((off + t) / 3600.0)
                    v_all.append(v)
        off += last                       # the next segment's clock restarts too
    return t_all, v_all, resumes


def _ga_gaps(paths, tol):
    """Generations and generation-level stalls from the GA logs (all segments, in order)."""
    gaps, gens = [], 0
    prev_gen, run_best, last_imp, expect_row = -1, -np.inf, 0, False
    for rd in paths:
        gl = os.path.join(rd, "GADMA_GA.log")
        if not os.path.exists(gl):
            continue
        with open(gl, errors="replace") as fh:
            for line in fh:
                if line.startswith("Generation #"):
                    try:
                        g = int(line[12:].strip().rstrip("."))
                    except ValueError:
                        continue
                    if g < prev_gen:                   # a new GA run (next structure stage)
                        run_best, last_imp = -np.inf, g
                    if g != prev_gen:                  # a resumed GA repeats its current generation
                        gens += 1
                    prev_gen, expect_row = g, True
                elif expect_row and line[:2] == "0\t":
                    expect_row = False
                    try:
                        val = float(line.split("\t")[1])
                    except (ValueError, IndexError):
                        continue
                    if val >= run_best + tol:
                        if np.isfinite(run_best):
                            gaps.append(prev_gen - last_imp)
                        run_best, last_imp = val, prev_gen
    return gens, gaps


def _final_y(paths):
    ys = []
    for rd in paths:
        gl = os.path.join(rd, "GADMA_GA.log")
        if os.path.exists(gl):
            with open(gl, errors="replace") as fh:
                for line in fh:
                    m = re.match(r"\s*y:\s*(-?[0-9.eE+-]+)", line)
                    if m:
                        try:
                            ys.append(float(m.group(1)))
                        except ValueError:
                            pass
    ys = [y for y in ys if np.isfinite(y)]
    return max(ys) if ys else None


def repeat_traces(d, tol=1.0, max_points=200):
    """Convergence of every GADMA repeat, from its eval_file (time, logL of each evaluation) and
    GADMA_GA.log (best value of each genetic-algorithm generation), including the logs archived
    before each resume from a checkpoint.

    Per repeat: evaluations, hours, best logL, hours until the best-so-far first came within `tol`
    of its final value, and the longest run of generations without an improvement of >= `tol`
    that was later followed by one (`longest_productive_gap`). A 'Stuck generation number' below
    that gap would have stopped the search before an improvement it went on to find.
    Evaluations made after the last checkpoint of a killed attempt were lost with it and are not
    counted (the resumed run repeats that work)."""
    out = []
    for sub in sorted(os.listdir(d), key=lambda x: (len(x), x)):
        if not (sub.isdigit() and os.path.isdir(os.path.join(d, sub))):
            continue
        paths = _segments(d, sub)
        t_all, v_all, resumes = _read_evals(paths)
        n_seg = sum(1 for p in paths if os.path.exists(os.path.join(p, "eval_file")))
        if not v_all:
            # older outputs without archived history: a repeat that had already finished when the
            # run was resumed has no evaluations of its own; keep its final value
            y = _final_y(paths)
            if y is not None:
                out.append({"repeat": int(sub), "evaluations": 0, "hours": None, "best_loglik": y,
                            "hours_to_best": None, "fraction_of_time_to_best": None, "generations": 0,
                            "longest_productive_gap": None, "restored": True, "resume_hours": [],
                            "history_complete": False, "trace_hours": [], "trace_best": []})
            continue
        best = np.maximum.accumulate(np.array(v_all))
        final = float(best[-1])
        hit = int(np.argmax(best >= final - tol))
        gens, gaps = _ga_gaps(paths, tol)
        step = max(1, len(best) // max_points)
        out.append({"repeat": int(sub), "evaluations": len(v_all), "hours": t_all[-1], "best_loglik": final,
                    "hours_to_best": t_all[hit], "fraction_of_time_to_best": t_all[hit] / t_all[-1] if t_all[-1] else None,
                    "generations": gens, "longest_productive_gap": max(gaps) if gaps else None,
                    "resume_hours": [round(x, 4) for x in resumes], "log_segments": n_seg,
                    "history_complete": True,
                    "trace_hours": [round(x, 4) for x in t_all[::step]] + [round(t_all[-1], 4)],
                    "trace_best": [round(float(x), 3) for x in best[::step]] + [round(final, 3)]})
    return out


def draw_traces(ax, traces):
    """Best-so-far curves, with dotted vertical lines where a run was resumed from a checkpoint.
    Repeats with no evaluations of their own (finished before a resume, in outputs written before
    log archiving existed) appear as dashed lines at their final value. The y-range always includes
    every repeat's final value, so a repeat stuck far below the best stays visible."""
    marked = False
    for r in traces:
        lab = f"repeat {r['repeat']} ({r['best_loglik']:.1f})"
        if r.get("restored") or not r["trace_hours"]:
            ax.axhline(r["best_loglik"], ls="--", lw=1.1, color="0.45", label=lab + ", finished before resume")
        else:
            ln, = ax.plot(r["trace_hours"], r["trace_best"], lw=1.4, label=lab)
            for h in r.get("resume_hours") or []:
                ax.axvline(h, ls=":", lw=0.9, color=ln.get_color(), alpha=0.7,
                           label=None if marked else "resumed from checkpoint")
                marked = True
    if traces:
        top = max(r["best_loglik"] for r in traces)
        lo = min([min(r["trace_best"][len(r["trace_best"]) // 5:] or r["trace_best"])
                  for r in traces if r["trace_best"]] + [r["best_loglik"] for r in traces])
        ax.set_ylim(lo - 0.05 * (top - lo + 1), top + 0.05 * (top - lo + 1))


def plot_traces(traces, title, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(6, 3.6))
    draw_traces(ax, traces)
    ax.set_xlabel("hours (optimisation stages concatenated)")
    ax.set_ylabel("best log-likelihood so far")
    ax.set_title(title, fontsize=9)
    ax.legend(fontsize=7, frameon=False)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


def graph_to_newick(g, extant):
    by_name = {d.name: d for d in g.demes}
    children = {d.name: [] for d in g.demes}
    roots = []
    for d in g.demes:
        if d.ancestors:
            # attach to the ancestor contributing the most
            anc = d.ancestors[max(range(len(d.ancestors)), key=lambda k: d.proportions[k])]
            children[anc].append(d.name)
        else:
            roots.append(d.name)

    def rec(name):
        kids = sorted(children[name], key=lambda c: by_name[c].start_time)  # youngest first
        rep = name if name in extant else None
        for c in kids:
            cs = rec(c)
            rep = cs if rep is None else f"({rep},{cs})"
        return rep if rep is not None else name

    trees = [rec(r) for r in roots]
    return (trees[0] if len(trees) == 1 else "(" + ",".join(trees) + ")") + ";"


def summarise_graph(g, extant):
    """Demes, splits (with founder size relative to the source deme) and migrations."""
    demes_info, splits, migrations = [], [], []
    for d in g.demes:
        e0, e1 = d.epochs[0], d.epochs[-1]
        demes_info.append({
            "name": d.name, "extant": d.name in extant,
            "start_time": None if d.start_time == float("inf") else float(d.start_time),
            "end_time": float(d.end_time),
            "ancestors": list(d.ancestors), "proportions": [float(x) for x in d.proportions],
            "size_at_start": float(e0.start_size), "size_at_end": float(e1.end_size),
            "epochs": [{"start_time": None if ep.start_time == float("inf") else float(ep.start_time),
                        "end_time": float(ep.end_time), "start_size": float(ep.start_size),
                        "end_size": float(ep.end_size), "size_function": ep.size_function}
                       for ep in d.epochs],
        })
        if d.ancestors:
            t = float(d.start_time)
            anc = d.ancestors[max(range(len(d.ancestors)), key=lambda k: d.proportions[k])]
            try:
                # source size just before the split (sizes are piecewise; take the value at t from above)
                src = float(g[anc].size_at(t)) if g[anc].end_time < t else float(g[anc].epochs[-1].end_size)
            except Exception:
                src = None
            founder = float(d.epochs[0].start_size)
            later = float(d.epochs[-1].end_size)
            splits.append({"child": d.name, "ancestors": list(d.ancestors), "time": t,
                           "founder_size": founder, "source_size": src,
                           "founder_ratio": founder / src if src else None,
                           # a founder event = founded small AND grew afterwards; a population that stays
                           # small (one constant epoch) is just small, not evidence of a founding bottleneck
                           "later_size": later, "growth_after_founding": later / founder if founder else None})
    for m in g.migrations:
        migrations.append({"source": m.source, "dest": m.dest, "rate": float(m.rate),
                           "start_time": None if m.start_time == float("inf") else float(m.start_time),
                           "end_time": float(m.end_time)})
    for p in g.pulses:
        for s, pr in zip(p.sources, p.proportions):
            migrations.append({"source": s, "dest": p.dest, "pulse_proportion": float(pr),
                               "time": float(p.time)})
    splits.sort(key=lambda x: -x["time"])
    return demes_info, splits, migrations


def pair_split_times(demes_list, population_order):
    """Divergence time of every pair of extant populations in one fitted graph (summarise_graph
    output): walk each lineage up (majority ancestor) to the first shared deme; the divergence is
    the latest start among the demes just below it."""
    demes_ = {d["name"]: d for d in demes_list}

    def path(n):
        out = [n]
        while demes_.get(out[-1], {}).get("ancestors"):
            d = demes_[out[-1]]
            out.append(d["ancestors"][max(range(len(d["ancestors"])), key=lambda k: d["proportions"][k])])
            if len(out) > 50:
                break
        return out
    ext = [p for p in population_order if p in demes_]
    res = {}
    for i, a in enumerate(ext):
        for b in ext[i + 1:]:
            pa, pb = path(a), path(b)
            common = next((x for x in pa if x in pb), None)
            if common is None:
                continue
            below = [q[q.index(common) - 1] for q in (pa, pb) if q.index(common) > 0]
            ts = [demes_[x]["start_time"] for x in below if demes_[x].get("start_time") is not None]
            if ts:
                res[tuple(sorted((a, b)))] = max(ts)
    return res


# repeats at the same likelihood whose reported quantities differ by more than this factor
# (max/min) are on a likelihood ridge: the data constrain a combination, not each value
PARAM_AGREE_FOLD = 1.25


def _repeat_yaml(rd):
    for stem in ("final_best_logLL_model", "current_best_logLL_model"):
        for suffix in ("_demes_code.py.yml", "_demes_code.yml"):
            p = os.path.join(rd, stem + suffix)
            if os.path.exists(p):
                return p
    return None


def repeat_parameter_agreement(d, fs_path, pops, fold, tol):
    """Do the GADMA repeats that reach the best likelihood also agree on what is reported?
    Each repeat's best model is re-evaluated on the same spectrum (moments), and among repeats within
    `tol` log-likelihood units of the best, the quantities the report uses are compared: divergence
    time of every pair of sampled populations, present-day size and founding fraction of every
    sampled population. Migration rates are listed but not used for the verdict (they are often weakly
    identified). Repeats that agree in likelihood but not in these values sit on a ridge of the
    likelihood surface."""
    import demes
    reps = []
    for sub in sorted(os.listdir(d), key=lambda x: (len(x), x)):
        rd = os.path.join(d, sub)
        if not (sub.isdigit() and os.path.isdir(rd)):
            continue
        y = _repeat_yaml(rd)
        if y is None:
            continue
        try:
            g = demes.load(y)
        except Exception:
            continue
        extant = [x.name for x in g.demes if x.end_time == 0]
        sampled = [p for p in pops if p in extant]
        ll, _, _ = recompute_ll(g, fs_path, sampled, fold=fold)
        if ll is None:
            continue
        info, splits, migs = summarise_graph(g, set(extant))
        q = {}
        for (a, b), t in pair_split_times(info, sampled).items():
            q[f"divergence {a}|{b}"] = ("time", t)
        by = {x["name"]: x for x in info}
        for p in sampled:
            q[f"present size {p}"] = ("size", by[p]["size_at_end"])
        for sp in splits:
            if sp["child"] in sampled and sp.get("founder_ratio"):
                q[f"founding fraction {sp['child']}"] = ("size", sp["founder_ratio"])
        for m in migs:
            if m.get("rate"):
                k = f"migration {m['source']}->{m['dest']}"
                q[k] = ("migration", max(m["rate"], q.get(k, ("", 0))[1]))
        reps.append({"repeat": int(sub), "loglik": ll, "quantities": q})
    out = {"n_repeats_with_model": len(reps), "fold_threshold": PARAM_AGREE_FOLD, "tolerance_logL": tol}
    if not reps:
        out["status"] = "unavailable"
        out["note"] = "no per-repeat demes models found"
        return out
    top = max(r["loglik"] for r in reps)
    at = [r for r in reps if top - r["loglik"] <= tol]
    out["repeats_at_best"] = [r["repeat"] for r in at]
    out["repeat_logliks"] = {str(r["repeat"]): r["loglik"] for r in reps}
    if len(at) < 2:
        out["status"] = "untestable"
        out["note"] = ("only one repeat reached the best likelihood, so whether the reported values are "
                       "reproducible cannot be checked; more repeats are needed")
        return out
    keys = sorted(set.intersection(*[set(r["quantities"]) for r in at]))
    rows = []
    for k in keys:
        kind = at[0]["quantities"][k][0]
        vals = {str(r["repeat"]): r["quantities"][k][1] for r in at}
        v = [x for x in vals.values() if x and x > 0]
        fold_range = max(v) / min(v) if len(v) == len(vals) else None
        rows.append({"quantity": k, "kind": kind, "values": vals, "fold_range": fold_range,
                     "agree": None if fold_range is None else fold_range <= PARAM_AGREE_FOLD})
    out["quantities"] = rows
    judged = [r for r in rows if r["kind"] in ("time", "size") and r["agree"] is not None]
    bad = [r for r in judged if not r["agree"]]
    out["status"] = "disagree" if bad else "agree"
    out["max_fold_range"] = max((r["fold_range"] for r in judged), default=None)
    out["disagreeing"] = [r["quantity"] for r in bad]
    return out


def recompute_ll(g, fs_path, pops, fold=False):
    """moments log-likelihood of the demes graph. fold=True when GADMA also fitted ancestral misidentification,
    which the demes graph does not carry: folding removes its effect, as in GADMA_CI."""
    try:
        import moments
    except ImportError:
        return None, "moments not installed"
    try:
        data = moments.Spectrum.from_file(fs_path)
        ns = [int(n) - 1 for n in data.shape]
        model = moments.Spectrum.from_demes(g, sampled_demes=pops, sample_sizes=ns)
        if fold and not data.folded:
            data = data.fold()
        if data.folded:
            model = model.fold()
        ll = float(moments.Inference.ll_multinom(model, data))
        return ll, None, (model, data)
    except Exception as e:  # keep the pipeline going; report the reason
        return None, f"{type(e).__name__}: {e}", None


def goodness_of_fit(model, data, pops, out_prefix):
    """Anscombe residuals of the data against the optimally scaled model SFS, summary statistics, and
    two figures: observed vs expected marginal SFS per population (easy to read), and moments'
    joint-SFS comparison (2- or 3-population panels with residual maps)."""
    import moments
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    scaled = moments.Inference.optimally_scaled_sfs(model, data)
    resid = moments.Inference.Anscombe_Poisson_residual(scaled, data)
    r = np.ma.compressed(np.ma.masked_invalid(resid))
    r = r[np.isfinite(r)]
    stats = {"n_cells": int(r.size),
             "rms_residual": float(np.sqrt(np.mean(r ** 2))) if r.size else None,
             "max_abs_residual": float(np.max(np.abs(r))) if r.size else None,
             "fraction_abs_gt3": float(np.mean(np.abs(r) > 3)) if r.size else None}
    # marginal 1D spectra: where in the frequency spectrum does the model miss?
    k = len(pops)
    fig, axes = plt.subplots(1, k, figsize=(3.2 * k, 3.0), squeeze=False)
    marg = {}
    for i, p in enumerate(pops):
        other = [j for j in range(k) if j != i]
        d1 = data.marginalize(other) if other else data
        m1 = scaled.marginalize(other) if other else scaled
        x = np.arange(len(d1))
        dv, mv = np.ma.filled(d1, np.nan), np.ma.filled(m1, np.nan)
        ok = ~np.ma.getmaskarray(d1)
        ax = axes[0][i]
        ax.plot(x[ok], dv[ok], "o", ms=3, color="#1f2933", label="observed")
        ax.plot(x[ok], mv[ok], "-", lw=1.4, color="#c2410c", label="model")
        ax.set_yscale("log")
        ax.set_title(p, fontsize=9)
        ax.set_xlabel("derived allele count" if not data.folded else "minor allele count")
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        rr = (dv[ok] - mv[ok]) / np.sqrt(np.maximum(mv[ok], 1e-12))
        marg[p] = {"max_abs_pearson_residual": float(np.nanmax(np.abs(rr))) if rr.size else None,
                   "singleton_obs_over_exp": float(dv[1] / mv[1]) if len(dv) > 1 and mv[1] > 0 else None}
    axes[0][0].set_ylabel("SNPs")
    axes[0][0].legend(fontsize=7, frameon=False)
    fig.tight_layout()
    fig.savefig(out_prefix + ".marginal_fit.png", dpi=160)
    plt.close(fig)
    stats["marginal"] = marg
    try:
        plt.figure(figsize=(9, 7) if k == 3 else (8, 6))
        fn = {2: moments.Plotting.plot_2d_comp_multinom, 3: moments.Plotting.plot_3d_comp_multinom}.get(k)
        if fn is not None:
            fn(model, data, resid_range=3, pop_ids=pops, show=False)
            plt.savefig(out_prefix + ".residuals.png", dpi=140, bbox_inches="tight")
        plt.close("all")
    except Exception as e:
        stats["residual_plot_error"] = f"{type(e).__name__}: {e}"
    return stats


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gadma-dir", required=True)
    ap.add_argument("--fs", required=True)
    ap.add_argument("--sfs-json", required=True)
    ap.add_argument("--set-id", required=True)
    ap.add_argument("--order-id", required=True)
    ap.add_argument("--criterion", choices=["logLL", "aic"], default="aic")
    ap.add_argument("--generation-time", type=float, default=None)
    ap.add_argument("--misid", action="store_true", help="model included ancestral misidentification")
    ap.add_argument("--run-id", default=None)
    ap.add_argument("--model-id", default="default")
    ap.add_argument("--final-structure", default="default")
    ap.add_argument("--no-migrations", action="store_true")
    ap.add_argument("--scaled-units", action="store_true",
                    help="no mutation rate was given: GADMA ran with mu*L = 1, so sizes/times are scaled by "
                         "Nanc = theta/4 rather than absolute")
    ap.add_argument("--out", required=True)
    ap.add_argument("--version", action="version", version=VERSION)
    a = ap.parse_args()

    import demes
    with open(a.sfs_json) as fh:
        info = json.load(fh)
    pops = info["pops"]
    res = {"set_id": a.set_id, "order_id": a.order_id, "population_order": pops,
           "ancestral_lineage": pops[0], "projections": info["projections"],
           "folded": info["folded"], "criterion": a.criterion,
           "generation_time": a.generation_time, "ancestral_misid": a.misid, "version": VERSION,
           "run_id": a.run_id or f"{a.set_id}__{a.order_id}", "model_id": a.model_id,
           "final_structure": a.final_structure, "no_migrations": a.no_migrations}
    res.update(parse_log(a.gadma_dir))
    # units mode / effective length / runtime written by the GADMA module
    ur = os.path.join(a.gadma_dir, "units_runtime.tsv")
    mode = "relative" if a.scaled_units else "fixed"
    if os.path.exists(ur):
        f = open(ur).read().split()
        if len(f) >= 4:
            mode = f[0]
            res["sfs_site_fraction"] = float(f[1])
            res["effective_sequence_length"] = int(float(f[2]))
            res["gadma_runtime_seconds"] = int(float(f[3]))
        if len(f) >= 6:
            res["gadma_cpus"], res["gadma_repeats_requested"] = int(f[4]), int(f[5])
        if len(f) >= 7:
            res["gadma_resumes"] = int(f[6])
        if len(f) >= 8:
            res["gadma_result_reused"] = f[7] == "1"
        if len(f) >= 10:   # absolute units: SNP-subsample factor and genome-wide callable length used
            res["sfs_snp_subsample"] = float(f[8])
            res["genome_callable_length"] = int(float(f[9])) if f[9] not in ("null", "") else None
        if len(f) >= 11:
            res["callable_length_source"] = f[10]
        if len(f) >= 13:   # share of SNPs kept by site-quality filters, and whether it scaled L
            res["site_quality_snp_survival"] = float(f[11])
            res["site_quality_scaling_applied"] = f[12] == "1"
    res["units_mode"] = mode
    try:
        tr = repeat_traces(a.gadma_dir, tol=max(1.0, REPEAT_TOL * abs(res.get("logLL_model_loglik") or 0)))
        if tr:
            res["repeat_traces"] = tr
            plot_traces(tr, f"{a.run_id or a.set_id}: GADMA repeats", a.out + ".convergence.png")
    except Exception as e:  # diagnostics must never stop the summary
        res["repeat_traces_error"] = f"{type(e).__name__}: {e}"
    res["times_comparable_across_sets"] = mode in ("absolute", "relative")
    y = find_best_yaml(a.gadma_dir, a.criterion) or find_best_yaml(a.gadma_dir, "logLL")
    if y is None:
        res["error"] = "no demes YAML found in GADMA output"
        with open(a.out + ".json", "w") as fh:
            json.dump(res, fh, indent=2)
        print(res["error"], file=sys.stderr)
        return
    shutil.copy(y, a.out + ".demes.yml")
    g = demes.load(y)
    extant = [d.name for d in g.demes if d.end_time == 0]
    missing = [p for p in pops if p not in extant]
    if missing:
        res["warning"] = f"population labels {missing} not among extant demes {extant}"
    res["demes_yaml_source"] = os.path.relpath(y, a.gadma_dir)
    res["time_units"] = {
        "absolute": f"{g.time_units} (absolute: mutation rate x callable length scaled by this SFS's site fraction)",
        "relative": f"{g.time_units} (relative units: no mutation rate; mu x callable genome fixed at 1, "
                    "so times/sizes are comparable across population sets but not absolute)",
        "fixed": f"{g.time_units} (one --sequence_length for every set: NOT comparable across sets)",
    }.get(mode, g.time_units)
    res["scaled_units"] = mode == "relative"
    res["newick"] = graph_to_newick(g, set(extant))
    res["demes"], res["splits"], res["migrations"] = summarise_graph(g, set(extant))
    ll, err, md = recompute_ll(g, a.fs, [p for p in pops if p in extant], fold=a.misid)
    if md is not None:
        try:
            res["goodness_of_fit"] = goodness_of_fit(md[0], md[1], [p for p in pops if p in extant], a.out)
        except Exception as e:
            res["goodness_of_fit_error"] = f"{type(e).__name__}: {e}"
    try:
        tol = (res.get("repeat_convergence") or {}).get("tolerance_logL") or max(1.0, REPEAT_TOL * abs(ll or 0))
        res["repeat_parameters"] = repeat_parameter_agreement(a.gadma_dir, a.fs, [p for p in pops if p in extant],
                                                              a.misid, tol)
    except Exception as e:
        res["repeat_parameters_error"] = f"{type(e).__name__}: {e}"
    res["loglik_recomputed"] = ll
    res["loglik_recomputed_basis"] = "folded SFS (misid not in demes graph)" if a.misid else "SFS as fitted"
    if err:
        res["loglik_recompute_error"] = err
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import demesdraw
        fig, ax = plt.subplots(figsize=(6, 5))
        demesdraw.tubes(g, ax=ax, log_time=False)
        ax.set_title(f"{a.set_id} | order {'>'.join(pops)}", fontsize=9)
        fig.tight_layout()
        fig.savefig(a.out + ".tubes.png", dpi=180)
        plt.close(fig)
    except Exception as e:
        res["plot_error"] = f"{type(e).__name__}: {e}"
    for png in ("best_aic_model.png", "best_claic_model.png", "best_logLL_model.png"):
        p = os.path.join(a.gadma_dir, png)
        if os.path.exists(p):
            shutil.copy(p, a.out + ".gadma_model.png")
            break
    with open(a.out + ".json", "w") as fh:
        json.dump(res, fh, indent=2)
    print(json.dumps({k: res.get(k) for k in ("set_id", "order_id", "newick", "loglik_recomputed")}))


if __name__ == "__main__":
    main()
