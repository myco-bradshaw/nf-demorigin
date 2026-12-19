#!/usr/bin/env python3
"""
gadma_ci_refit.py — fallback confidence intervals for the best model of a population set when the
Godambe intervals of GADMA_CI could not be computed (best model not at a likelihood optimum, or
a non-positive-definite information matrix).

The best model is chosen exactly as in the report (make_report.rank_topologies). If its Godambe
CIs are complete nothing is done. Otherwise:

  1. Re-optimise. GADMA's best parameters are polished by a local, bounded optimisation
     (L-BFGS-B on log-parameters, within a factor --bound-fold of GADMA's values) on the observed
     spectrum. A non-converged GADMA run usually stopped short of the optimum, and the Godambe
     approximation needs one.
  2. Godambe at the re-optimised point. If the gradient is now ~0 and the Hessian positive
     definite, these are the CIs (ci_method "Godambe (re-optimised)").
  3. Otherwise, bootstrap refits: the model is re-optimised on each of the first --bootstraps
     block-bootstrap spectra, starting from the re-optimised point. The spread of the estimates
     (SD of log-parameters) gives CIs = estimate x exp(±1.96 SD) (ci_method "bootstrap refit").
     Block bootstrap spectra carry the linkage between SNPs, so these intervals are valid for
     linked SNPs. A parameter whose refits pile up at the search bound is flagged: its interval is
     open on that side.

Every interval records how it was obtained. "value" stays GADMA's value (so reports can match
parameters to the summary); "value_reoptimised" is the polished estimate the CI is centred on.

Founder tests (--founder-tests, every best model, converged or not): for each population whose size
changes after it splits off (a founding size, then growth or decline to the present size), the model is
refitted with that population held at one size since the split (founding size = present size, every other
parameter free), and the two fits are compared by a likelihood-ratio test adjusted for linked SNPs
(Coffman et al. 2016, moments.Godambe.LRT_adjust, on the block-bootstrap spectra). The tested parameter
(present / founding size, 1 in the simpler model) is interior, so the adjusted statistic is referred to
chi-square with 1 df. Results: "founder_tests" in the JSON.

Output: <run_id>.ci_refit.json (status: done | not_needed | failed) and .ci_refit.tsv.
"""
import argparse
import glob
import hashlib
import json
import logging
import math
import os
import shutil
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
import gadma_ci as gc  # noqa: E402
from demorigin_version import VERSION  # noqa: E402

PENALTY = 1e12
REFIT_ALGORITHM = 3     # bump when the refit procedure changes, so stored results are not reused
# moments warns on every trial point where the model spectrum dips below 0; harmless during a search
logging.getLogger("Inference").setLevel(logging.ERROR)
T0 = time.time()


def log(msg):
    print(f"[{time.time() - T0:7.0f}s] {msg}", file=sys.stderr, flush=True)


def make_objective(ev, data, u_full, idx, h=1e-3):
    """Negative log-likelihood and its forward-difference gradient (one parallel batch per call)."""
    def fg(x):
        if len(ev.cache) > 5000:
            ev.clear()
        u = u_full.copy()
        u[idx] = x
        # evaluated one at a time (no pool): the point itself first, since if it fails (invalid graph, or too
        # slow under a time limit) its gradient points would too, and evaluating them would cost k times as
        # long for nothing. With a pool, the whole batch runs at once (as fast as the point alone).
        if getattr(ev, "pool", None) is None:
            m0 = ev.batch([u])[0]
            if isinstance(m0, Exception):
                return PENALTY, np.zeros(len(idx))
        pts = [u]
        for i in idx:
            v = u.copy()
            v[i] += h
            pts.append(v)
        ms = ev.batch(pts)              # the point itself comes from the cache when evaluated above
        if isinstance(ms[0], Exception):
            return PENALTY, np.zeros(len(idx))
        f0 = -gc.ll(ms[0], data)
        g = np.array([(-gc.ll(m, data) - f0) / h if not isinstance(m, Exception) else 1e6 for m in ms[1:]])
        return f0, g
    return fg


def optimise(ev, data, u_start, idx, lo, hi, maxiter):
    from scipy.optimize import minimize
    fg = make_objective(ev, data, u_start, idx)
    # maxfun bounds the line searches too (each call = one parallel batch of k+1 model evaluations)
    r = minimize(fg, u_start[idx], jac=True, method="L-BFGS-B", bounds=list(zip(lo, hi)),
                 options={"maxiter": maxiter, "maxfun": 2 * maxiter})
    u = u_start.copy()
    u[idx] = r.x
    return u, -float(r.fun), r


# ---- bootstrap refits, one bootstrap spectrum per worker
_BOOT = {}


def _refit_one(b):
    ev = gc.Evaluator(gc._CTX["d0"], gc._CTX["params"], gc._CTX["pops"], gc._CTX["ns"], gc._CTX["folded"], 1)
    try:
        u, f, r = optimise(ev, _BOOT["boots"][b], _BOOT["u"], _BOOT["idx"], _BOOT["lo"], _BOOT["hi"],
                           _BOOT["maxiter"])
        return u[_BOOT["idx"]].tolist(), f, bool(r.success)
    except Exception as e:
        return None, None, str(e)


def founder_candidates(d0, params):
    """(deme name, index of its founding-size parameter, index of its present-size parameter) for every
    non-root deme whose first epoch changes size and has its own founding-size parameter."""
    out = []
    for i, dm in enumerate(d0["demes"]):
        if not dm.get("ancestors") or not dm.get("epochs"):
            continue
        ep = dm["epochs"][0]
        if ep.get("size_function", "constant") == "constant":
            continue
        s_ref, e_ref = ("demes", i, "epochs", 0, "start_size"), ("demes", i, "epochs", 0, "end_size")
        i_s = next((j for j, p in enumerate(params) if s_ref in p["refs"]), None)
        i_e = next((j for j, p in enumerate(params) if e_ref in p["refs"]), None)
        if i_s is None or i_e is None or i_s == i_e or len(params[i_s]["refs"]) != 1:
            continue    # founding size shared with another quantity: no clean nested model
        out.append((dm["name"], i_s, i_e))
    return out


def founder_tests(d0, params, u_full, ll_full, data, boots, pops, ns, folded, lo_fold, maxiter, cpus, eps):
    """Adjusted LRT of 'size change after the split' for every founder candidate (see the module docstring)."""
    import copy as _copy
    import moments
    from scipy.stats import chi2
    res = []
    for name, i_s, i_e in founder_candidates(d0, params):
        t1 = time.time()
        row = {"deme": name, "founding_size": float(np.exp(u_full[i_s])), "present_size": float(np.exp(u_full[i_e]))}
        try:
            # simpler model: the founding size is the present size (one size parameter for both)
            pn = _copy.deepcopy(params)
            pn[i_e]["refs"] = pn[i_e]["refs"] + pn[i_s]["refs"]
            del pn[i_s]
            u_n0 = np.delete(u_full, i_s)
            evn = gc.Evaluator(d0, pn, pops, ns, folded, cpus)
            idx = list(range(len(pn)))
            lb = math.log(lo_fold)
            un, lln, rn = optimise(evn, data, u_n0, idx, u_n0 - lb, u_n0 + lb, maxiter)
            evn.close()
            # the simpler model's fit, written in the full model's parameters with the tested ratio at 1:
            # full parameter j takes the null value of the parameter that now carries its refs
            def full_from_null(v):
                u = np.empty(len(params))
                for j in range(len(params)):
                    jn = j if j < i_s else j - 1
                    u[j] = v[jn] if j != i_s else v[i_e - (1 if i_e > i_s else 0)]
                return u
            u_null_full = full_from_null(un)
            # reparameterised full model: parameter i_s carries present / founding = ratio
            def func_ex(p, ns_):
                u = np.log(np.asarray(p, float))
                u[i_s] = u[i_e] - u[i_s]       # founding = present / ratio
                return gc.model_spectrum(d0, params, u, pops, ns_, folded)
            p0 = np.exp(u_null_full)
            p0[i_s] = 1.0
            import inspect
            kw = ({"check_hessian": False} if "check_hessian" in inspect.signature(moments.Godambe.LRT_adjust).parameters
                  else {})     # moments < 1.4 has no such option
            adj = float(moments.Godambe.LRT_adjust(func_ex, boots, list(p0), data, [i_s], multinom=True, eps=eps, **kw))
            D = max(0.0, 2.0 * (ll_full - lln))
            D_adj = adj * D
            row.update(loglik_size_change=ll_full, loglik_constant=lln, D=D, adjustment=adj, D_adjusted=D_adj,
                       p_value=float(chi2.sf(D_adj, 1)), constant_fit_iterations=int(rn.nit),
                       constant_fit_message=str(rn.message), seconds=round(time.time() - t1, 1))
            row["supported"] = bool(row["p_value"] < 0.05)
            if lln > ll_full + 1e-6:
                row["note"] = ("the constant-size fit reached a higher log-likelihood than the size-change fit, "
                               "which therefore is not at its optimum")
        except Exception as e:      # one failed test never stops the refit
            row.update(error=f"{type(e).__name__}: {e}")
        log(f"founder test {name}: " + (f"p = {row['p_value']:.3g} (D_adj {row['D_adjusted']:.2f})"
                                        if "p_value" in row else row.get("error", "")))
        res.append(row)
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--summaries", nargs="+", required=True, help="GADMA_SUMMARIZE JSONs of one population set")
    ap.add_argument("--cis", nargs="+", required=True, help="GADMA_CI JSONs of the same fits")
    ap.add_argument("--gadma-dirs", nargs="+", required=True)
    ap.add_argument("--fs", nargs="+", required=True, help="spectra (<topology id>.fs)")
    ap.add_argument("--bootstrap-dirs", nargs="+", required=True, help="<topology id>_bootstrap directories")
    ap.add_argument("--criterion", choices=["logLL", "aic"], default="aic")
    ap.add_argument("--fold", action="store_true")
    ap.add_argument("--cpus", type=int, default=1)
    ap.add_argument("--bootstraps", type=int, default=20, help="bootstrap spectra to refit (0 = re-optimise only)")
    ap.add_argument("--maxiter", type=int, default=20,
                    help="L-BFGS-B iterations per bootstrap refit (the re-optimisation on the data gets 3x)")
    ap.add_argument("--bound-fold", type=float, default=100.0,
                    help="parameters are searched within this factor of GADMA's values")
    ap.add_argument("--eps", type=float, default=0.01)
    ap.add_argument("--founder-tests", action="store_true",
                    help="adjusted likelihood-ratio test of each size change after a split (see above)")
    ap.add_argument("--store", default="",
                    help="directory outliving the task: finished refits are kept there by input fingerprint and "
                         "reused, so an hours-long refit is never repeated for identical inputs")
    ap.add_argument("--version", action="version", version=VERSION)
    a = ap.parse_args()

    import make_report as mr
    summaries = [json.load(open(p)) for p in a.summaries]
    cis = {}
    for p in a.cis:
        try:
            cis[os.path.basename(p).replace(".ci.json", "")] = json.load(open(p))
        except Exception:
            pass
    summaries = [s for s in summaries if s.get("set_id")]
    if not summaries:
        sys.exit("no usable summaries")
    _, best = mr.rank_topologies(summaries, cis)
    sid = summaries[0]["set_id"]
    run = best[sid]
    rid = run.get("run_id") or f"{run['set_id']}__{run['order_id']}"
    out = {"version": VERSION, "run_id": rid, "set_id": sid, "status": "not_needed"}
    ci = cis.get(rid, {})
    rows0 = [r for r in ci.get("parameters", []) if r.get("kind") not in ("-", None)]
    conv = (ci.get("convergence") or {}).get("converged")
    complete = bool(rows0) and all(np.isfinite(float(r.get("ci95_low", np.nan))) for r in rows0)
    t0 = time.time()
    FT = {}     # founder-test inputs, set once the full model's best point is known

    def finish(res, rows=()):
        if a.founder_tests and FT and "founder_tests" not in res:
            res["founder_tests"] = founder_tests(FT["d0"], FT["params"], FT["u"], FT["ll"], FT["data"], FT["boots"],
                                                 FT["pops"], FT["ns"], FT["folded"], a.bound_fold, a.maxiter,
                                                 a.cpus, a.eps)
        res["seconds"] = round(time.time() - t0, 1)
        gc.write_outputs(rid, res, list(rows), extra_cols=("value_reoptimised", "at_refit_bound", "n_refits"),
                         suffix=".ci_refit")
        if a.store and res.get("input_fingerprint") and (res.get("status") == "done" or res.get("founder_tests")):
            try:
                os.makedirs(a.store, exist_ok=True)
                for ext in (".ci_refit.json", ".ci_refit.tsv"):
                    tmp = os.path.join(a.store, f".{rid}.{res['input_fingerprint']}{ext}.tmp")
                    shutil.copy(rid + ext, tmp)
                    os.replace(tmp, os.path.join(a.store, f"{rid}.{res['input_fingerprint']}{ext}"))
            except OSError as e:
                log(f"could not store the refit: {e}")
        print(json.dumps({k: res.get(k) for k in ("run_id", "status", "method", "loglik_gadma",
                                                    "loglik_reoptimised", "seconds")}))

    if conv and complete:
        out["reason"] = "Godambe CIs of the best model are complete"
        if not a.founder_tests:
            return finish(out)
    else:
        out["reason"] = ("best model not at a likelihood optimum" if not conv else
                         "some Godambe variances are not positive")

    # ---- inputs of the best fit
    gdir = next((d for d in a.gadma_dirs if os.path.basename(d.rstrip("/")) == f"{rid}_gadma"), None)
    topo = run.get("topology_id") or f"{run['set_id']}__{run['order_id']}"
    fs = next((f for f in a.fs if os.path.basename(f) == f"{topo}.fs"), None)
    bdir = next((d for d in a.bootstrap_dirs if os.path.basename(d.rstrip("/")) == f"{topo}_bootstrap"), None)
    yml = gc.find_demes_yaml(gdir, a.criterion) if gdir else None
    if not (yml and fs and bdir):
        out.update(status="failed", reason=f"inputs of {rid} not found (gadma dir {gdir}, fs {fs}, bootstraps {bdir})")
        return finish(out)
    fold, p_mis, mis_info = gc.misid_setup(gdir, yml, a.fold)     # as GADMA_CI
    out.update(mis_info)
    # ---- a stored result for exactly these inputs?
    h = hashlib.md5()
    for f in [yml, fs] + sorted(glob.glob(os.path.join(bdir, "*.fs"))):
        h.update(open(f, "rb").read())
    h.update(json.dumps([REFIT_ALGORITHM, fold, p_mis, a.founder_tests, a.bootstraps, a.maxiter, a.bound_fold, a.eps, a.criterion,
                         run["population_order"]]).encode())
    key = h.hexdigest()
    stored = os.path.join(a.store, f"{rid}.{key}") if a.store else ""
    if stored and os.path.exists(stored + ".ci_refit.json"):
        for ext in (".ci_refit.json", ".ci_refit.tsv"):
            shutil.copy(stored + ext, rid + ext)
        log(f"reusing stored refit {stored} (same model, spectra and settings)")
        return
    out["input_fingerprint"] = key
    g, data, boots = gc.load(yml, fs, bdir, fold)
    pops = [p for p in run["population_order"] if p in {d.name for d in g.demes if d.end_time == 0}]
    ns = [n - 1 for n in data.shape]
    d0 = g.asdict()
    params = gc.free_parameters(d0)
    if p_mis is not None and not data.folded:
        params.append(gc.misid_parameter(p_mis))
    u0 = np.log([p["value"] for p in params])
    ev = gc.Evaluator(d0, params, pops, ns, data.folded, a.cpus)
    # parameters that can be moved at all (perturbation keeps the graph valid)
    idx = []
    for i in range(len(params)):
        ok = True
        for sgn in (1, -1):
            u = u0.copy()
            u[i] += sgn * 2 * a.eps
            ok &= not isinstance(ev(u), Exception)
        if ok:
            idx.append(i)
    lb = math.log(a.bound_fold)
    lo, hi = u0[idx] - lb, u0[idx] + lb
    for k, i in enumerate(idx):         # p_misid stays below 0.5
        if params[i]["kind"] == "misid":
            hi[k] = min(hi[k], math.log(gc.MISID_MAX))
            lo[k] = min(lo[k], hi[k] - 1e-6)
    m0 = ev(u0)
    ll0 = gc.ll(m0, data)
    out.update(loglik_gadma=ll0, n_parameters=len(idx), bound_fold=a.bound_fold, folded_for_ci=bool(data.folded))
    FT.update(d0=d0, params=params, u=u0, ll=ll0, data=data, boots=boots, pops=pops, ns=ns, folded=data.folded)
    if conv and complete:       # Godambe CIs complete: only the founder tests, at GADMA's optimum
        ev.close()
        return finish(out)

    # ---- 1. re-optimise on the observed spectrum
    log(f"{rid}: {out['reason']}; re-optimising {len(idx)} parameters from logL {ll0:.2f}")
    # one run with a parallel gradient: it gets 3x the iterations of each bootstrap refit
    u1, ll1, r1 = optimise(ev, data, u0, idx, lo, hi, 3 * a.maxiter)
    log(f"re-optimised logL {ll1:.2f} after {r1.nit} iterations ({r1.message})")
    if ll1 < ll0:
        u1, ll1 = u0, ll0
    out.update(loglik_reoptimised=ll1, loglik_improvement=ll1 - ll0, reoptimise_iterations=int(r1.nit),
               reoptimise_message=str(r1.message))
    FT.update(u=u1, ll=ll1)     # founder tests against the re-optimised fit
    reopt = {i: float(np.exp(u1[i])) for i in range(len(params))}

    # ---- 2. Godambe at the re-optimised point
    ev.clear()
    log("Godambe at the re-optimised point")
    res2, rows2 = gc.godambe(ev, params, u1, data, boots, a.eps)
    log(f"converged={(res2.get('convergence') or {}).get('converged')}")
    out["convergence"] = res2.get("convergence")
    for k in ("claic", "claic_penalty", "claic_valid", "bootstrap_sufficient", "warning", "condition_number"):
        if k in res2:
            out[f"reoptimised_{k}"] = res2[k]
    rows = []
    good = (res2.get("convergence") or {}).get("converged") and all(np.isfinite(r["se_log"]) for r in rows2
                                                                     if r["kind"] != "-")
    if good:
        out.update(status="done", method="Godambe at the re-optimised optimum")
        for r in rows2:
            if r["kind"] == "-":
                continue
            i = r["param_index"]
            rows.append(dict(r, value=float(np.exp(u0[i])), value_reoptimised=reopt[i],
                             ci_method="Godambe (re-optimised)", at_refit_bound="", n_refits=0))
        ev.close()
        return finish(out, rows)

    # ---- 3. bootstrap refits
    B = min(a.bootstraps, len(boots))
    if B < 2:
        out.update(status="failed", method="none",
                   reason=out["reason"] + "; re-optimisation did not reach an optimum and bootstrap refits are off "
                          "or have fewer than 2 spectra")
        ev.close()
        return finish(out)
    ev.close()
    _BOOT.update(boots=boots[:B], u=u1, idx=idx, lo=lo, hi=hi, maxiter=a.maxiter)
    log(f"bootstrap refits: {B} spectra on {min(a.cpus, B)} CPUs")
    if a.cpus > 1:
        import multiprocessing as mp
        with mp.get_context("fork").Pool(min(a.cpus, B)) as pool:
            fits = pool.map(_refit_one, range(B), chunksize=1)
    else:
        fits = [_refit_one(b) for b in range(B)]
    ok = [np.array(x[0]) for x in fits if x[0] is not None]
    log(f"{len(ok)} of {B} refits finished")
    out.update(n_refits=len(ok), n_refits_failed=B - len(ok), refits_converged=sum(1 for x in fits if x[2] is True))
    if len(ok) < 2:
        out.update(status="failed", method="none", reason=out["reason"] + "; bootstrap refits failed")
        return finish(out)
    U = np.vstack(ok)
    sd = U.std(axis=0, ddof=1)
    tol = 1e-3
    for j, i in enumerate(idx):
        p = params[i]
        at_lo = np.mean(U[:, j] <= lo[j] + tol)
        at_hi = np.mean(U[:, j] >= hi[j] - tol)
        flag = ";".join(s for s, f in (("lower", at_lo), ("upper", at_hi)) if f > 0.2)
        v1 = reopt[i]
        se = float(sd[j]) if np.isfinite(sd[j]) and sd[j] < 50 else float("nan")
        rows.append({"parameter": f"{p['kind']}_{j + 1}", "kind": p["kind"], "description": p["desc"][0],
                     "value": float(np.exp(u0[i])), "value_reoptimised": v1, "se_log": se,
                     "ci95_low": v1 * math.exp(-1.96 * se) if np.isfinite(se) else float("nan"),
                     "ci95_high": v1 * math.exp(1.96 * se) if np.isfinite(se) else float("nan"),
                     "ci_fold_width": math.exp(2 * 1.96 * se) if np.isfinite(se) else float("nan"),
                     "gradient_se_units": float("nan"),
                     "ci_method": f"bootstrap refit (B={len(ok)})", "at_refit_bound": flag, "n_refits": len(ok)})
    out.update(status="done", method=f"bootstrap refits of the re-optimised model on {len(ok)} block-bootstrap spectra")
    warn = []
    if out["refits_converged"] < 0.8 * len(ok):
        warn.append(f"Only {out['refits_converged']} of {len(ok)} bootstrap refits converged within "
                    f"--ci_refit_maxiter {a.maxiter}: refits stopped early stay near their starting point, so these "
                    "intervals are probably too narrow. Raise --ci_refit_maxiter.")
    if out.get("reoptimise_message", "").startswith("STOP: TOTAL NO"):
        warn.append("The re-optimisation itself hit the iteration limit, so the centre of the intervals may still "
                    "not be the optimum.")
    if any(r["at_refit_bound"] for r in rows):
        warn.append("Some parameters pile up at the search bound (a factor of "
                          f"{a.bound_fold:g} from GADMA's value) in the bootstrap refits: their intervals are open on "
                          "that side (at_refit_bound).")
    if warn:
        out["warning"] = " ".join(warn)
    return finish(out, rows)


if __name__ == "__main__":
    main()
