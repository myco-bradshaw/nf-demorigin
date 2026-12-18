#!/usr/bin/env python3
"""
gadma_ci.py — 95% confidence intervals for the parameters of a GADMA best model,
using the Godambe information matrix (Coffman et al. 2016, MBE 33:591), which is
valid for linked SNPs.

  * the model is the demes graph GADMA exported (any structure, no per-model code)
  * free parameters are read from the graph: split/epoch times (equal times are
    tied so the graph stays valid), epoch sizes, migration rates, pulse proportions.
    The ancestral (root) size is fixed as the reference because the multinomial
    likelihood is invariant to overall scale.
  * H  = Hessian of the log-likelihood on the observed SFS (log-parameters)
    J  = mean outer product of score vectors on block-bootstrap SFS
    Godambe = H J^-1 H ;  SE(log p) = sqrt(diag(Godambe^-1))
  * CI = value x exp(±1.96 SE)  (asymmetric, always positive)
  * convergence checks: the log-likelihood gradient must be ~0 and H positive definite
    at GADMA's best parameters; otherwise the run is flagged and affected CIs are NaN
    (never silently clipped to zero width)
  * CLAIC = -2 logL + 2 tr(J H^-1) (Varin & Vidoni 2005), the composite-likelihood
    analogue of AIC, used to rank topologies when SNPs are linked

Outputs: <out>.ci.tsv, <out>.ci.json
"""
import argparse
import copy
import glob
import json
import math
import os
import sys

import numpy as np

from demorigin_version import VERSION  # noqa: E402,F401  (single source of the version)


def load(demes_path, fs, bootstrap_dir, fold=False):
    import demes
    import moments
    g = demes.load(demes_path)
    data = moments.Spectrum.from_file(fs)
    boots = [moments.Spectrum.from_file(f) for f in sorted(glob.glob(os.path.join(bootstrap_dir, "*.fs")))]
    if fold:
        data = data.fold() if not data.folded else data
        boots = [b.fold() if not b.folded else b for b in boots]
    return g, data, boots


def find_demes_yaml(gadma_dir, criterion):
    """The graph GADMA_SUMMARIZE reports (same lookup), read straight from GADMA's output."""
    sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
    import summarize_gadma as sg
    return sg.find_best_yaml(gadma_dir, criterion) or sg.find_best_yaml(gadma_dir, "logLL")


def free_parameters(d):
    """Return list of params; each = dict(kind, desc, value, refs=[(path...)])."""
    params = []
    times = {}

    def add_time(v, ref, desc):
        if v is None or not np.isfinite(v) or v <= 0:
            return
        key = round(float(v), 9)
        if key not in times:
            times[key] = {"kind": "time", "value": float(v), "refs": [], "desc": []}
        times[key]["refs"].append(ref)
        times[key]["desc"].append(desc)

    root = next(i for i, dm in enumerate(d["demes"]) if not dm.get("ancestors"))
    for i, dm in enumerate(d["demes"]):
        st = dm.get("start_time")
        if st not in (None, "Infinity") and isinstance(st, (int, float)) and math.isfinite(st):
            add_time(st, ("demes", i, "start_time"), f"start of {dm['name']} (split)")
        prev = None  # parameter that sets the size at the end of the previous epoch
        for k, ep in enumerate(dm["epochs"]):
            add_time(ep.get("end_time"), ("demes", i, "epochs", k, "end_time"), f"end of {dm['name']} epoch {k + 1}")
            const = ep.get("size_function", "constant") == "constant"
            start_ref = ("demes", i, "epochs", k, "start_size")
            end_ref = ("demes", i, "epochs", k, "end_size")
            # GADMA keeps sizes continuous between epochs: tie this start to the previous end
            if prev is not None and math.isclose(ep["start_size"], prev["value"], rel_tol=1e-6):
                prev["refs"].append(start_ref)
                start_p = prev
                if const:
                    prev["refs"].append(end_ref)
            elif i == root and k == 0:
                start_p = None  # reference size, fixed
            else:
                start_p = {"kind": "size", "value": float(ep["start_size"]),
                           "refs": [start_ref] + ([end_ref] if const else []),
                           "desc": [f"{dm['name']} size, epoch {k + 1}" + ("" if const else " (start)")]}
                params.append(start_p)
            if const:
                prev = start_p if start_p is not None else {"value": float(ep["start_size"]), "refs": []}
            else:
                endp = {"kind": "size", "value": float(ep["end_size"]), "refs": [end_ref],
                        "desc": [f"{dm['name']} size, epoch {k + 1} (end, {ep['size_function']})"]}
                params.append(endp)
                prev = endp
    for j, m in enumerate(d.get("migrations", [])):
        if m.get("rate", 0) > 0:
            params.append({"kind": "migration", "value": float(m["rate"]),
                           "refs": [("migrations", j, "rate")],
                           "desc": [f"migration {m.get('source')} -> {m.get('dest')}"]})
        add_time(m.get("start_time") if isinstance(m.get("start_time"), (int, float)) else None,
                 ("migrations", j, "start_time"), "migration start")
        add_time(m.get("end_time"), ("migrations", j, "end_time"), "migration end")
    for j, p in enumerate(d.get("pulses", [])):
        for q, pr in enumerate(p.get("proportions", [])):
            if pr > 0:
                params.append({"kind": "pulse", "value": float(pr), "refs": [("pulses", j, "proportions", q)],
                               "desc": [f"pulse into {p.get('dest')}"]})
        add_time(p.get("time"), ("pulses", j, "time"), "pulse time")
    tparams = sorted(times.values(), key=lambda x: -x["value"])
    for t in tparams:
        t["desc"] = ["; ".join(dict.fromkeys(t["desc"]))]
    return tparams + params


def set_ref(d, ref, value):
    obj = d
    for r in ref[:-1]:
        obj = obj[r]
    obj[ref[-1]] = value


def build(d0, params, logvals):
    import demes
    d = copy.deepcopy(d0)
    for p, lv in zip(params, logvals):
        for ref in p["refs"]:
            set_ref(d, ref, float(np.exp(lv)))
    return demes.Builder.fromdict(d).resolve()


MISID_MAX = 0.5   # beyond half, "misidentified" and "correct" swap roles


def misid_parameter(p):
    """The ancestral-misidentification share as a free parameter (no refs in the graph: applied to the spectrum)."""
    return {"kind": "misid", "value": float(p), "refs": [], "desc": ["ancestral misidentification (p_misid)"]}


def model_spectrum(d0, params, logvals, pops, ns, folded=False):
    """Expected spectrum: the graph with these log-parameters, then any p_misid applied, then folded if asked."""
    import moments
    m = moments.Spectrum.from_demes(build(d0, params, logvals), sampled_demes=pops, sample_sizes=ns)
    for p, lv in zip(params, logvals):
        if p["kind"] == "misid":
            q = min(float(np.exp(lv)), MISID_MAX)
            m = (1 - q) * m + q * moments.Numerics.reverse_array(m)
    return m.fold() if folded else m


def misid_setup(gadma_dir, demes_path, requested):
    """How the fit's ancestral misidentification is handled: (fold, p_misid or None, fields for the result).
    GADMA's p_misid (gadma_patched.py) becomes a free parameter on the unfolded spectrum. A fit with p_misid
    whose value cannot be read is folded instead; a fit without one (requested or not) uses the spectrum as is."""
    sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
    import summarize_gadma as sg
    fitted = bool(requested and sg.misid_fitted(gadma_dir or os.path.dirname(demes_path)))
    p = sg.misid_estimate(demes_path) if fitted else None
    fold = bool(fitted and p is None)
    info = {"ancestral_misid_requested": bool(requested), "ancestral_misid_fitted": fitted, "p_misid": p,
            "ancestral_misid_handling": ("p_misid a free parameter, unfolded spectrum" if p is not None and p > 1e-6
                                         else "p_misid fitted at 0: none applied" if p is not None
                                         else "folded (p_misid value not found)" if fold
                                         else "none")}
    return fold, (p if p is not None and p > 1e-6 else None), info


# --------------------------------------------------------------------------- model evaluation
# Workers are forked after _CTX is set, so they inherit the graph, parameters and sample sizes.
_CTX = {}


def _timeout(signum, frame):
    raise TimeoutError("model evaluation exceeded its time limit")


def _eval_one(u):
    """Expected spectrum at log-parameters u, or the exception (invalid graph, or, with _CTX['eval_timeout'],
    an evaluation slower than that many seconds: extreme parameters can make moments integrate for hours)."""
    import signal
    limit = _CTX.get("eval_timeout")
    old = None
    if limit:
        try:
            old = signal.signal(signal.SIGALRM, _timeout)
            signal.setitimer(signal.ITIMER_REAL, float(limit))
        except ValueError:          # not the main thread: no time limit
            limit = None
    try:
        return model_spectrum(_CTX["d0"], _CTX["params"], np.asarray(u), _CTX.get("pops"), _CTX.get("ns"),
                              _CTX.get("folded", False))
    except Exception as e:  # invalid graph after perturbation, or the time limit
        return e
    finally:
        if limit:
            signal.setitimer(signal.ITIMER_REAL, 0)
            if old is not None:
                signal.signal(signal.SIGALRM, old)


class Evaluator:
    """Expected spectra for log-parameter vectors, cached, evaluated in parallel batches."""

    def __init__(self, d0, params, pops, ns, folded, cpus=1):
        _CTX.update(d0=d0, params=params, pops=pops, ns=ns, folded=folded)
        self.cache = {}
        self.cpus = max(1, int(cpus))
        self.pool = None
        if self.cpus > 1:
            import multiprocessing as mp
            try:
                self.pool = mp.get_context("fork").Pool(self.cpus)
            except (ValueError, OSError):
                self.pool = None

    @staticmethod
    def key(u):
        return tuple(np.round(np.asarray(u, float), 12))

    def batch(self, us):
        todo = list({self.key(u): u for u in us if self.key(u) not in self.cache}.items())
        if todo:
            vals = (self.pool.map(_eval_one, [u for _, u in todo], chunksize=1) if self.pool and len(todo) > 1
                    else [_eval_one(u) for _, u in todo])
            for (k, _), v in zip(todo, vals):
                self.cache[k] = v
        return [self.cache[self.key(u)] for u in us]

    def __call__(self, u):
        return self.batch([u])[0]

    def clear(self):
        self.cache = {}

    def close(self):
        if self.pool:
            self.pool.close()
            self.pool.join()
            self.pool = None


def ll(m, x):
    import moments
    return float(moments.Inference.ll_multinom(m, x))


def godambe(ev, params, u0, data, boots, eps=0.01):
    """Godambe CIs, CLAIC and convergence diagnostics at log-parameters u0.
    Returns (res, rows): res holds the run-level fields, rows one dict per parameter."""
    res = {}
    k_all = len(params)
    # every point needed, evaluated in one parallel batch
    pts = []
    for i in range(k_all):
        for sgn in (2, -2, 1, -1):
            u = u0.copy()
            u[i] += sgn * eps
            pts.append(u)
    for i in range(k_all):
        for j in range(i + 1, k_all):
            for si, sj in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
                u = u0.copy()
                u[i] += si * eps
                u[j] += sj * eps
                pts.append(u)
    ev.batch([u0] + pts)
    # drop parameters whose perturbation makes the graph invalid (e.g. touching a constraint)
    keep = []
    for i in range(k_all):
        ok = True
        for sgn in (2, -2):
            u = u0.copy()
            u[i] += sgn * eps
            if isinstance(ev(u), Exception):
                ok = False
        keep.append(ok)
    dropped = [params[i]["desc"][0] for i in range(k_all) if not keep[i]]
    idx = [i for i in range(k_all) if keep[i]]
    k = len(idx)
    res["dropped"] = dropped
    if k == 0 or len(boots) < 2:
        res["error"] = "no estimable parameters" if k == 0 else "fewer than 2 bootstrap spectra"
        return res, []

    def step(*pairs):
        u = u0.copy()
        for i, s_ in pairs:
            u[idx[i]] += s_ * eps
        return ev(u)

    m0 = ev(u0)
    if isinstance(m0, Exception):
        raise RuntimeError(f"model cannot be evaluated: {m0}")
    f0 = ll(m0, data)
    H = np.zeros((k, k))
    for i in range(k):
        H[i, i] = (ll(step((i, 2)), data) - 2 * f0 + ll(step((i, -2)), data)) / (4 * eps ** 2)
        for j in range(i + 1, k):
            h = (ll(step((i, 1), (j, 1)), data) - ll(step((i, 1), (j, -1)), data)
                 - ll(step((i, -1), (j, 1)), data) + ll(step((i, -1), (j, -1)), data)) / (4 * eps ** 2)
            H[i, j] = H[j, i] = h
    H = -H
    plus = [step((i, 1)) for i in range(k)]
    minus = [step((i, -1)) for i in range(k)]
    J = np.zeros((k, k))
    for b in boots:
        sc = np.array([(ll(plus[i], b) - ll(minus[i], b)) / (2 * eps) for i in range(k)])
        J += np.outer(sc, sc)
    J /= len(boots)
    # ---- convergence diagnostics at this point
    grad = np.array([(ll(plus[i], data) - ll(minus[i], data)) / (2 * eps) for i in range(k)])
    eig = np.linalg.eigvalsh((H + H.T) / 2)
    # gradient relative to the curvature: |g_i| / sqrt(H_ii) is the distance (in SE units) to the optimum
    dist_se = np.abs(grad) / np.sqrt(np.clip(np.diag(H), 1e-300, None))
    converged = bool(eig.min() > 0 and np.all(dist_se < 1.0))
    res["convergence"] = {
        "converged": converged,
        "hessian_min_eigenvalue": float(eig.min()),
        "max_gradient_in_se_units": float(dist_se.max()),
        "note": ("OK: gradient ~0 and Hessian positive definite at the reported optimum."
                 if converged else
                 "NOT CONVERGED: the reported best model is not a local optimum (non-zero gradient "
                 "or indefinite Hessian). Increase --gadma_repeats / run longer; CIs for affected "
                 "parameters are reported as NaN."),
    }
    try:
        res["claic"] = float(-2 * f0 + 2 * np.trace(J @ np.linalg.inv(H)))
        res["claic_penalty"] = float(np.trace(J @ np.linalg.inv(H)))
    except np.linalg.LinAlgError:
        res["claic"] = None
    # The penalty tr(J H^-1) is only meaningful at a likelihood optimum (H positive definite).
    # Away from one it can be arbitrarily large or negative, so CLAIC must not be used to rank.
    res["claic_valid"] = bool(converged and res.get("claic") is not None and res.get("claic_penalty", -1) > 0)
    # J is estimated from the bootstrap spectra; with fewer replicates than ~3x the number of
    # parameters it is rank-deficient/noisy and Godambe CIs are unstable.
    res["bootstrap_sufficient"] = len(boots) >= 3 * k
    if not res["bootstrap_sufficient"]:
        res["warning"] = (res.get("warning", "") + f" Only {len(boots)} bootstrap spectra for {k} parameters "
                          f"(need >= {3 * k}); increase --n_bootstrap (200 recommended for 1,2,2 models).").strip()
    try:
        G = H @ np.linalg.inv(J) @ H
        cov = np.linalg.inv(G)
        res["condition_number"] = float(np.linalg.cond(G))
    except np.linalg.LinAlgError:
        G = H @ np.linalg.pinv(J) @ H
        cov = np.linalg.pinv(G)
        res["warning"] = "singular information matrix; pseudo-inverse used — some parameters are not identifiable"
    var = np.diag(cov)
    # a negative variance means the information matrix is not positive definite: no valid CI.
    # Godambe CIs assume the estimate is a likelihood optimum; if it is not, none are valid.
    se = np.where(var > 0, np.sqrt(np.abs(var)), np.nan)
    if not converged:
        se = np.full_like(se, np.nan)
    se = np.where(se > 50, np.nan, se)  # exp(1.96*50): numerically unbounded, not a usable CI
    if np.any(var <= 0):
        res.setdefault("warning", "")
        res["warning"] += (" Some parameters have non-positive Godambe variance (fit not at an optimum or "
                           "not identifiable); their CIs are NaN.")
    rows = []
    for r, i in enumerate(idx):
        p = params[i]
        v = float(np.exp(u0[i]))
        rows.append({"parameter": f"{p['kind']}_{r + 1}", "kind": p["kind"], "description": p["desc"][0],
                     "value": v, "se_log": float(se[r]),
                     "ci95_low": v * math.exp(-1.96 * se[r]) if np.isfinite(se[r]) else float("nan"),
                     "ci95_high": v * math.exp(1.96 * se[r]) if np.isfinite(se[r]) else float("nan"),
                     "ci_fold_width": math.exp(2 * 1.96 * se[r]) if np.isfinite(se[r]) else float("nan"),
                     "gradient_se_units": float(dist_se[r]),
                     "ci_method": "Godambe" if np.isfinite(se[r]) else "none",
                     "param_index": i})
    for name in dropped:
        rows.append({"parameter": "-", "kind": "-", "description": name + " (not estimable: at a constraint)",
                     "value": float("nan"), "se_log": float("nan"), "ci95_low": float("nan"),
                     "ci95_high": float("nan"), "ci_fold_width": float("nan"), "gradient_se_units": float("nan"),
                     "ci_method": "none"})
    res.update({"loglik": f0, "n_parameters": k})
    return res, rows


CI_COLS = ["parameter", "kind", "description", "value", "se_log", "ci95_low", "ci95_high", "ci_fold_width",
           "gradient_se_units", "ci_method"]


def write_outputs(prefix, res, rows, extra_cols=(), suffix=".ci"):
    cols = CI_COLS + [c for c in extra_cols if c not in CI_COLS]
    with open(prefix + suffix + ".tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(f"{r.get(c, ''):.6g}" if isinstance(r.get(c), float) else str(r.get(c, ""))
                               for c in cols) + "\n")
    res = dict(res)
    res["parameters"] = [{k: v for k, v in r.items() if k != "param_index"} for r in rows]
    res.setdefault("note", "ci_fold_width > ~10 means the parameter is poorly constrained by the data.")
    with open(prefix + suffix + ".json", "w") as fh:
        json.dump(res, fh, indent=2)


def load_ci_dir(ci_dir):
    """{run_id: CI dict} from GADMA_CI (*.ci.json), with the fallback intervals of GADMA_CI_REFIT
    (*.ci_refit.json, status 'done') replacing the per-parameter rows of that run. Run-level fields
    used for ranking (convergence, CLAIC) stay those of GADMA_CI at GADMA's own optimum; the
    refit's summary is kept under 'refit'."""
    cis = {}
    if not ci_dir:
        return cis
    for f in glob.glob(os.path.join(ci_dir, "**", "*.ci.json"), recursive=True):
        try:
            cis[os.path.basename(f)[:-len(".ci.json")]] = json.load(open(f))
        except Exception:
            pass
    for f in glob.glob(os.path.join(ci_dir, "**", "*.ci_refit.json"), recursive=True):
        try:
            r = json.load(open(f))
        except Exception:
            continue
        rid = r.get("run_id")
        if not rid:
            continue
        c = cis.setdefault(rid, {})
        c["refit"] = {k: v for k, v in r.items() if k != "parameters"}
        if r.get("status") == "done" and r.get("parameters"):
            c["parameters_godambe"] = c.get("parameters", [])
            c["parameters"] = r["parameters"]
            c["ci_method_summary"] = r.get("method")
    return cis


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--demes", help="demes YAML of the model")
    src.add_argument("--gadma-dir", help="GADMA output directory (the reported best model is used)")
    ap.add_argument("--criterion", choices=["logLL", "aic"], default="aic",
                    help="with --gadma-dir: which best model (as in GADMA_SUMMARIZE)")
    ap.add_argument("--fs", required=True)
    ap.add_argument("--bootstrap-dir", required=True)
    ap.add_argument("--pops", required=True, help="comma-separated sampled demes, in SFS order")
    ap.add_argument("--fold", action="store_true",
                    help="the fit was asked for ancestral misidentification: GADMA's p_misid becomes a free parameter "
                         "(unfolded spectrum); a fit with p_misid whose value cannot be read is folded instead")
    ap.add_argument("--eps", type=float, default=0.01, help="step in log-parameter space")
    ap.add_argument("--cpus", type=int, default=1, help="parallel model evaluations")
    ap.add_argument("--out", required=True)
    ap.add_argument("--version", action="version", version=VERSION)
    a = ap.parse_args()

    demes_path = a.demes or find_demes_yaml(a.gadma_dir, a.criterion)
    if demes_path is None:
        res = {"version": VERSION, "error": "no demes YAML in the GADMA output"}
        write_outputs(a.out, res, [])
        print(res["error"], file=sys.stderr)
        return
    # the likelihood GADMA optimised: with its p_misid as a parameter, or (value unknown) folded
    fold, p_mis, mis_info = misid_setup(a.gadma_dir, demes_path, a.fold)
    g, data, boots = load(demes_path, a.fs, a.bootstrap_dir, fold)
    pops = a.pops.split(",")
    ns = [n - 1 for n in data.shape]
    d0 = g.asdict()
    params = free_parameters(d0)
    if p_mis is not None and not data.folded:
        params.append(misid_parameter(p_mis))
    u0 = np.log([p["value"] for p in params])
    res = {"version": VERSION, "n_bootstrap": len(boots), "method": "Godambe (Coffman et al. 2016)",
           "time_units": g.time_units, "fixed_reference": "ancestral (root) size",
           "folded_for_ci": bool(fold or data.folded), **mis_info, "demes_source": os.path.basename(demes_path)}
    ev = Evaluator(d0, params, pops, ns, data.folded, a.cpus)
    try:
        r, rows = godambe(ev, params, u0, data, boots, a.eps)
    except RuntimeError as e:
        ev.close()
        sys.exit(f"best model cannot be evaluated: {e}")
    ev.close()
    res.update(r)
    write_outputs(a.out, res, rows)
    if res.get("error"):
        print(res["error"], file=sys.stderr)
        return
    fin = [x["ci_fold_width"] for x in rows if np.isfinite(x["ci_fold_width"])]
    print(f"{res['n_parameters']} parameters, {len(boots)} bootstraps; converged={res['convergence']['converged']}; "
          f"CLAIC={res.get('claic')}; widest CI fold-width {max(fin) if fin else float('nan'):.2f}")


if __name__ == "__main__":
    main()
