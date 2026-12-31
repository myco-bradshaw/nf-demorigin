#!/usr/bin/env python3
"""
museum_bias.py — how much does treating museum specimens as sampled today bias the split times of a
population set's best GADMA model? A parametric bootstrap with the real sampling design.

GADMA (moments / dadi) assumes every sample was taken at the same time. Specimens collected decades
before the modern ones carry fewer of the mutations, drift and splits that happened since, so a fit that
treats them as contemporary can place splits too recently (or too far back). With an introduction only a
few hundred years old, and specimens spanning a century, that can move a date across the year of a historical event.

For the best model of the set (chosen as in the report):
  1. truth   = GADMA's fitted demes graph (absolute units: sizes in individuals, times in generations);
  2. design  = the set's analysed samples, each at its collection time: (latest collection year - year) /
               generation time, in generations before the most recent sample (unknown year = most recent);
  3. simulate R spectra with msprime under the truth with that design (diploid samples, the same projection
               and folding as the data; --sim-bp of sequence in unlinked --chunk-bp pieces);
  4. refit   = the analysis as the pipeline does it: every sample treated as contemporary, the model
               re-optimised from the truth (L-BFGS-B on log-parameters, as in GADMA_CI_REFIT), the overall
               scale set by the simulated number of segregating sites;
  5. control = the same with every sample at time 0, which isolates the effect of sampling times from the
               small-sample and optimiser bias of the refit itself.

The museum bias of a split time is median(refit / truth) / median(control refit / truth). The report
divides the split time by it (drawing from the replicate ratios) to give dates and P(after the threshold
year) corrected for sampling times. Missing data, damage and genotyping error are not simulated.

Output: <set_id>.museum_bias.json / .tsv (status: done | not_needed | skipped | failed).
"""
import argparse
import json
import math
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
import gadma_ci as gc  # noqa: E402
from demorigin_version import VERSION  # noqa: E402
from demorigin_io import read_popmap, read_years  # noqa: E402

T0 = time.time()


def log(msg):
    print(f"[{time.time() - T0:7.0f}s] {msg}", file=sys.stderr, flush=True)


def hyper(N, K, m):
    denom = math.comb(N, m)
    return np.array([math.comb(K, k) * math.comb(N - K, m - k) / denom for k in range(m + 1)])


def design(pops, pm, years, g_time, ploidy):
    """Samples of each population with their sampling time in generations before the latest one."""
    yrs = [years[s] for s, p in pm.items() if p in pops and years.get(s) is not None]
    y_ref = max(yrs) if yrs else None
    out = {p: [] for p in pops}
    for s, p in pm.items():
        if p in out:
            y = years.get(s)
            out[p].append((s, 0.0 if (y is None or y_ref is None) else (y_ref - y) / g_time))
    return out, y_ref


def msprime_compatible(graph, steps=20):
    """msprime takes constant or exponential sizes; GADMA also fits linear ones. Replace each linear epoch by
    `steps` constant pieces at the size halfway through each piece (only for simulating; the refit keeps the
    linear model)."""
    import demes
    d = graph.asdict()
    changed = False
    for deme in d["demes"]:
        start = deme.get("start_time", math.inf)
        new = []
        for e in deme["epochs"]:
            if e.get("size_function") != "linear":
                new.append(e)
                start = e["end_time"]
                continue
            changed = True
            t0, t1, n0, n1 = start, e["end_time"], e["start_size"], e["end_size"]
            for k in range(steps):
                lo = t1 if k == steps - 1 else t0 - (t0 - t1) * (k + 1) / steps
                f = (k + 0.5) / steps
                size = n0 + (n1 - n0) * f
                piece = {kk: v for kk, v in e.items() if kk not in ("start_size", "end_size", "size_function", "end_time")}
                new.append(dict(piece, start_size=size, end_size=size, size_function="constant", end_time=lo))
            start = t1
        deme["epochs"] = new
    return demes.Graph.fromdict(d) if changed else graph


def simulate_fs(graph, des, ns, folded, mu, rec, sim_bp, chunk_bp, seed, ploidy, contemporary=False):
    """One spectrum: msprime under `graph` with the sampling design, projected to ns."""
    import msprime
    dem = msprime.Demography.from_demes(msprime_compatible(graph))
    pops = list(des)
    sets, node_pop = [], []
    for p in pops:
        for smp, t in des[p]:
            pl = ploidy.get(smp, ploidy.get(None, 2)) if isinstance(ploidy, dict) else ploidy
            sets.append(msprime.SampleSet(1, population=p, time=0.0 if contemporary else t, ploidy=pl))
            node_pop += [p] * pl
    node_pop = np.array(node_pop)
    fs = np.zeros([n + 1 for n in ns])
    cache = {}
    n_chunks = max(1, int(round(sim_bp / chunk_bp)))
    for c in range(n_chunks):
        ts = msprime.sim_ancestry(samples=sets, demography=dem, sequence_length=chunk_bp,
                                  recombination_rate=rec, random_seed=seed * 1000 + c + 1)
        ts = msprime.sim_mutations(ts, rate=mu, discrete_genome=False, random_seed=seed * 1000 + c + 7)
        if ts.num_sites == 0:
            continue
        G = ts.genotype_matrix() > 0          # sites x sample nodes (infinite sites: 0 ancestral, 1 derived)
        counts = np.stack([G[:, node_pop == p].sum(1) for p in pops], axis=1)
        totals = [int((node_pop == p).sum()) for p in pops]
        keys, mult = np.unique(counts, axis=0, return_counts=True)
        for key, m in zip(map(tuple, keys), mult):
            arr = cache.get(key)
            if arr is None:
                arr = None
                for K, N, n in zip(key, totals, ns):
                    v = hyper(N, int(K), n)
                    arr = v if arr is None else np.multiply.outer(arr, v)
                cache[key] = arr
            fs += m * arr
    import moments
    sp = moments.Spectrum(fs, pop_ids=pops)
    return sp.fold() if folded else sp


def split_times(graph, pops):
    import summarize_gadma as sg
    demes_info, _, _ = sg.summarise_graph(graph, set(pops))
    return sg.pair_split_times(demes_info, pops)


# ---- refit parameterisation: times as positive increments, so the graph stays valid
def time_increments(params, u0, time_idx, other_idx, valid):
    """Map a free vector x to GADMA log-parameters u. The time parameters are refitted as positive increments
    over the next-younger time (t_(1) = e^x1, t_(k) = t_(k-1) + e^xk), which keeps every ordering the demes
    graph needs (split before child epochs, ...) whatever the optimiser does. A ±2% nudge of one time,
    as used before, breaks that order when two times nearly coincide, and such times were silently left
    out of the refit. Tied times are separated by 1e-4 of the oldest; `valid(u)` picks the tie order that
    gives a valid graph. Other refitted parameters (--refit-params all) stay on GADMA's log scale."""
    import itertools
    order = sorted(time_idx, key=lambda i: u0[i])
    t = np.exp(u0[order]) if order else np.array([])
    groups, k = [], 0
    while k < len(order):                     # runs of (near-)equal times
        j = k
        while j + 1 < len(order) and t[j + 1] - t[k] <= 1e-6 * t[-1]:
            j += 1
        groups.append(order[k:j + 1])
        k = j + 1

    def build(order_):
        tt = np.exp(u0[order_])
        inc = (np.maximum(np.diff(np.concatenate([[0.0], np.sort(tt)])), 1e-4 * tt.max()) if tt.size
               else np.array([]))
        x0 = np.concatenate([np.log(inc), u0[other_idx]])

        def to_u(x):
            u = u0.copy()
            if order_:
                u[order_] = np.log(np.cumsum(np.exp(x[:len(order_)])))
            u[other_idx] = x[len(order_):]
            return u
        return x0, to_u
    tied = [g for g in groups if len(g) > 1]
    for perm in itertools.product(*[list(itertools.permutations(g)) for g in tied]) if tied else [()]:
        it = iter(perm)
        cand = [i for g in groups for i in (list(next(it)) if len(g) > 1 else g)]
        x0, to_u = build(cand)
        if valid(to_u(x0)):
            return x0, to_u, cand
        if sum(len(g) for g in tied) > 6:          # too many ties to try every order
            break
    x0, to_u = build(order)
    return x0, to_u, order


def refit(ev, data, x0, to_u, bound, maxiter, h=1e-3):
    """L-BFGS-B on x (forward-difference gradient); a failed point costs one evaluation, not k + 1."""
    from scipy.optimize import minimize
    import gadma_ci_refit as cr

    def fg(x):
        u = to_u(x)
        m0 = ev(u)
        if isinstance(m0, Exception):
            return cr.PENALTY, np.zeros(len(x))
        f0 = -gc.ll(m0, data)
        pts = []
        for i in range(len(x)):
            v = x.copy()
            v[i] += h
            pts.append(to_u(v))
        ms = ev.batch(pts)
        g = np.array([(-gc.ll(m, data) - f0) / h if not isinstance(m, Exception) else 1e6 for m in ms])
        return f0, g
    lb = math.log(bound)
    r = minimize(fg, x0, jac=True, method="L-BFGS-B", bounds=list(zip(x0 - lb, x0 + lb)),
                 options={"maxiter": maxiter, "maxfun": 2 * maxiter})
    return to_u(r.x), -float(r.fun), r


# ---- one replicate per worker
_W = {}


def _one(job):
    rep, contemporary = job
    w = _W
    try:
        sim = simulate_fs(w["graph"], w["design"], w["ns"], w["folded"], w["mu"], w["rec"], w["sim_bp"],
                          w["chunk_bp"], w["seed"] + rep + (100000 if contemporary else 0), w["ploidy"],
                          contemporary)
        ev = gc.Evaluator(w["d0"], w["params"], w["pops"], w["ns"], w["folded"], 1)
        u, f, r = refit(ev, sim, w["x0"], w["to_u"], w["bound"], w["maxiter"])
        gh = gc.build(w["d0"], w["params"], u)
        import moments
        # overall scale: the multinomial fit keeps the root size fixed; set it from the segregating sites
        m = moments.Spectrum.from_demes(gh, sampled_demes=w["pops"], sample_sizes=w["ns"],
                                        theta=4 * w["n0"] * w["mu"] * w["sim_bp"])
        if w["folded"]:
            m = m.fold()
        c = float(sim.S() / m.S()) if m.S() > 0 else float("nan")
        st = {"|".join(k): v * c for k, v in split_times(gh, w["pops"]).items()}
        return {"rep": rep, "contemporary": contemporary, "loglik": f, "converged": bool(r.success),
                "scale": c, "segregating": float(sim.S()), "split_times": st}
    except Exception as e:
        return {"rep": rep, "contemporary": contemporary, "error": f"{type(e).__name__}: {e}"}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--summaries", nargs="+", required=True, help="GADMA_SUMMARIZE JSONs of one population set")
    ap.add_argument("--cis", nargs="*", default=[], help="GADMA_CI JSONs (for the ranking, as in the report)")
    ap.add_argument("--gadma-dirs", nargs="+", required=True)
    ap.add_argument("--fs", nargs="+", required=True, help="spectra (<topology id>.fs): projection and folding")
    ap.add_argument("--popmap", required=True, help="analysed samples (QC-cleaned popmap)")
    ap.add_argument("--years", required=True, help="sample,year table")
    ap.add_argument("--generation-time", type=float, required=True, help="years per generation")
    ap.add_argument("--mutation-rate", type=float, required=True, help="per bp per generation")
    ap.add_argument("--recombination-rate", type=float, default=1e-8, help="per bp per generation, within chunks")
    ap.add_argument("--reps", type=int, default=10, help="replicates with the real sampling times (and as many controls)")
    ap.add_argument("--sim-bp", type=float, default=10e6, help="sequence simulated per replicate")
    ap.add_argument("--chunk-bp", type=float, default=1e6, help="unlinked pieces of this length")
    ap.add_argument("--ploidy", type=int, default=2)
    ap.add_argument("--haploid", default=None, help="haploid sample names, one per line (others: --ploidy)")
    ap.add_argument("--criterion", choices=["logLL", "aic"], default="aic")
    ap.add_argument("--fold", action="store_true", help="data were folded for the fit (ancestral misidentification)")
    ap.add_argument("--maxiter", type=int, default=30)
    ap.add_argument("--refit-params", choices=["times", "all"], default="times",
                    help="parameters re-optimised in each refit: the times (sizes and migration at the fitted "
                         "values; default) or all")
    ap.add_argument("--bound-fold", type=float, default=100.0)
    ap.add_argument("--cpus", type=int, default=1)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--version", action="version", version=VERSION)
    a = ap.parse_args()

    import make_report as mr
    summaries = [s for s in (json.load(open(p)) for p in a.summaries) if s.get("set_id")]
    cis = {}
    for p in a.cis:
        try:
            cis[os.path.basename(p).replace(".ci.json", "")] = json.load(open(p))
        except Exception:
            pass
    if not summaries:
        sys.exit("no usable summaries")
    _, best = mr.rank_topologies(summaries, cis)
    sid = summaries[0]["set_id"]
    run = best[sid]
    rid = run.get("run_id") or f"{run['set_id']}__{run['order_id']}"
    out = {"version": VERSION, "set_id": sid, "run_id": rid, "status": "skipped"}

    def finish(res, rows=()):
        res["seconds"] = round(time.time() - T0, 1)
        with open(f"{sid}.museum_bias.json", "w") as fh:
            json.dump(res, fh, indent=1)
        with open(f"{sid}.museum_bias.tsv", "w") as fh:
            cols = ["pair", "split_time_fitted", "n_reps", "n_controls", "ratio_median", "ratio_low", "ratio_high",
                    "control_ratio_median", "museum_bias", "split_time_corrected"]
            fh.write("\t".join(cols) + "\n")
            for r in rows:
                fh.write("\t".join(f"{r[c]:.6g}" if isinstance(r.get(c), float) else str(r.get(c, "")) for c in cols) + "\n")
        print(json.dumps({k: res.get(k) for k in ("set_id", "status", "reason", "seconds")}))

    if run.get("units_mode") != "absolute":
        out["reason"] = "needs absolute units (--mutation_rate with a callable length): the simulation needs sizes and times"
        return finish(out)
    import demes
    import summarize_gadma as sg
    gdir = next((d for d in a.gadma_dirs if os.path.basename(d.rstrip("/")) == f"{rid}_gadma"), None)
    yml = sg.find_best_yaml(gdir, a.criterion) if gdir else None
    topo = run.get("topology_id") or f"{run['set_id']}__{run['order_id']}"
    fsf = next((f for f in a.fs if os.path.basename(f) == f"{topo}.fs"), None)
    if not (yml and fsf):
        out.update(status="failed", reason=f"inputs of {rid} not found (gadma dir {gdir}, fs {fsf})")
        return finish(out)
    g = demes.load(yml)
    if str(g.time_units).startswith("year"):
        # GADMA writes years when given a generation time: msprime and the per-generation mutation rate need
        # generations. The bias is a ratio, so the unit does not reach the report.
        g = g.in_generations()
    elif not str(g.time_units).startswith("generation"):
        out["reason"] = f"model time units are {g.time_units}, neither generations nor years"
        return finish(out)
    out["time_units"] = "generations"
    import moments
    data = moments.Spectrum.from_file(fsf)
    # the simulated spectra are polarised without error, so a fitted p_misid needs no counterpart here; fold
    # only when the fit has p_misid but its value cannot be read (as GADMA_CI), or the data are folded
    fold_mis, _p, mis_info = gc.misid_setup(gdir, yml, a.fold)
    out.update(mis_info)
    folded = bool(fold_mis or data.folded)
    pops = [p for p in run["population_order"] if p in {d.name for d in g.demes if d.end_time == 0}]
    ns = [n - 1 for n in data.shape]
    pm = read_popmap(a.popmap)
    years = read_years(a.years)
    des, y_ref = design(pops, pm, years, a.generation_time, a.ploidy)
    # per-sample ploidy: haploid samples (e.g. cultures) among diploid ones are simulated as one chromosome
    hap = set()
    if a.haploid and os.path.exists(a.haploid):
        with open(a.haploid) as fh:
            hap = {ln.split()[0] for ln in fh if ln.strip()}
    ploidy_of = {None: a.ploidy, **{s_: 1 for p in pops for s_, _ in des[p] if s_ in hap}}
    out["haploid_samples"] = sorted(k for k in ploidy_of if k is not None)
    if any(sum(ploidy_of.get(s_, a.ploidy) for s_, _ in des[p]) < n for p, n in zip(pops, ns)):
        out.update(status="failed", reason="fewer sampled chromosomes than the projection in some population")
        return finish(out)
    tmax = max((t for p in pops for _, t in des[p]), default=0.0)
    out.update(latest_collection_year=y_ref, generation_time=a.generation_time, mutation_rate=a.mutation_rate,
               recombination_rate=a.recombination_rate, sim_bp=a.sim_bp, chunk_bp=a.chunk_bp,
               sample_times={p: {"n": len(des[p]), "max_generations": max((t for _, t in des[p]), default=0.0),
                                 "n_older_than_now": sum(1 for _, t in des[p] if t > 0)} for p in pops})
    if tmax <= 0:
        out.update(status="not_needed", reason="all samples of the set share one collection time")
        return finish(out)
    # a sample older than its population in the model cannot be placed: sample it just after the founding
    gd = {d.name: d for d in g.demes}
    clamped = 0
    for p in pops:
        st = gd[p].start_time
        if math.isfinite(st):
            new = []
            for s, t in des[p]:
                if t >= st:
                    clamped += 1
                    t = 0.99 * st
                new.append((s, t))
            des[p] = new
    out["samples_older_than_their_population"] = clamped
    d0 = g.asdict()
    params = gc.free_parameters(d0)
    u0 = np.log([p["value"] for p in params])
    root = next(d for d in g.demes if not d.ancestors)
    n0 = float(root.epochs[0].start_size)
    ev = gc.Evaluator(d0, params, pops, ns, folded, 1)
    t_eval = time.time()
    ev(u0)
    t_eval = time.time() - t_eval
    # Refit the times only (default): the bias is a ratio of split times, sizes stay at the fitted values,
    # and the overall scale still comes from the segregating sites. Far fewer parameters, so each optimiser
    # step costs that many fewer model evaluations. --refit-params all re-optimises everything.
    time_idx = [i for i in range(len(params)) if params[i]["kind"] == "time"]
    # other parameters (--refit-params all) are refitted when a small nudge either way keeps the graph valid
    # (migration rates at 0 have no log scale to move on)
    other = [i for i in range(len(params)) if a.refit_params == "all" and params[i]["kind"] != "time"
             and np.isfinite(u0[i])
             and all(not isinstance(ev(u), Exception) for u in (u0 + 0.02 * np.eye(len(u0))[i], u0 - 0.02 * np.eye(len(u0))[i]))]

    def valid(u):
        return not isinstance(ev(u), Exception)
    x0, to_u, t_order = time_increments(params, u0, time_idx, other, valid)
    idx = t_order + other
    if not idx:
        out.update(status="failed", reason="no parameter of the best model can be refitted")
        return finish(out)
    ev.close()
    # refits wander: a model evaluation far from the fitted values can take hours (tiny sizes over long
    # times); such points count as failed evaluations (a penalty for the optimiser)
    gc._CTX["eval_timeout"] = max(10.0, 4 * t_eval)
    out["eval_seconds_at_fit"] = round(t_eval, 2)
    out["refit_params"] = a.refit_params
    out["refitted"] = [" / ".join(params[i]["desc"]) for i in idx]
    out["eval_time_limit_seconds"] = gc._CTX["eval_timeout"]
    truth = {"|".join(k): v for k, v in split_times(g, pops).items()}
    _W.update(graph=g, design=des, ns=ns, folded=folded, mu=a.mutation_rate, rec=a.recombination_rate,
              sim_bp=a.sim_bp, chunk_bp=a.chunk_bp, seed=a.seed, ploidy=ploidy_of, d0=d0, params=params, pops=pops,
              u0=u0, x0=x0, to_u=to_u, bound=a.bound_fold, maxiter=a.maxiter, n0=n0)
    jobs = [(r, False) for r in range(a.reps)] + [(r, True) for r in range(a.reps)]
    log(f"{sid} ({rid}): {a.reps} replicates with collection times up to {tmax:.0f} generations back, "
        f"{a.reps} contemporary controls, {len(idx)} of {len(params)} parameters refitted ({a.refit_params}), {a.cpus} CPUs")
    if a.cpus > 1:
        import multiprocessing as mp
        with mp.get_context("fork").Pool(min(a.cpus, len(jobs))) as pool:
            res = pool.map(_one, jobs, chunksize=1)
    else:
        res = [_one(j) for j in jobs]
    errs = [r["error"] for r in res if "error" in r]
    good = [r for r in res if "error" not in r]
    out.update(replicates=[{k: v for k, v in r.items()} for r in res], n_failed=len(errs))
    if errs:
        out["errors"] = sorted(set(errs))[:5]
    rows = []
    for pair, t_true in truth.items():
        rat = [r["split_times"][pair] / t_true for r in good if not r["contemporary"] and pair in r["split_times"]
               and np.isfinite(r["split_times"][pair])]
        ctl = [r["split_times"][pair] / t_true for r in good if r["contemporary"] and pair in r["split_times"]
               and np.isfinite(r["split_times"][pair])]
        if len(rat) < 2 or len(ctl) < 2:
            continue
        cm = float(np.median(ctl))
        bias = float(np.median(rat)) / cm
        rows.append({"pair": pair, "split_time_fitted": float(t_true), "n_reps": len(rat), "n_controls": len(ctl),
                     "ratio_median": float(np.median(rat)), "ratio_low": float(np.percentile(rat, 2.5)),
                     "ratio_high": float(np.percentile(rat, 97.5)), "control_ratio_median": cm,
                     "museum_bias": bias, "split_time_corrected": float(t_true / bias),
                     # replicate ratios relative to the control: the report draws from these
                     "bias_draws": [x / cm for x in rat]})
    if not rows:
        out.update(status="failed", reason="too few replicates finished: " + "; ".join(out.get("errors", [])))
        return finish(out)
    out.update(status="done", pairs={r["pair"]: r for r in rows},
               note="museum_bias > 1: treating old specimens as contemporary makes this split look older than it "
                    "is; < 1: younger. Corrected split time = fitted / museum_bias. Missing data, damage and "
                    "genotyping error are not simulated.")
    return finish(out, rows)


if __name__ == "__main__":
    main()
