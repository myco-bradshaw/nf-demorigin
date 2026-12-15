#!/usr/bin/env python3
"""Readers for ADMIXTURE / TreeMix / f-statistics outputs (shared by make_report.py
and export_results.py)."""
import csv
import glob
import gzip
import os
import re

import numpy as np



def _find(d, pattern):
    if not d:
        return []
    return sorted(glob.glob(os.path.join(d, "**", pattern), recursive=True))


def read_tsv(path):
    if not path or not os.path.exists(path) or os.path.getsize(path) == 0:
        return []
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


# ----------------------------------------------------------------------------- ADMIXTURE
def read_admixture(d, popmap=None):
    cv_path = (_find(d, "cv_errors.tsv") or [None])[0]
    if not cv_path:
        return None
    cv = [{"K": int(r["K"]), "cv_error": float(r["cv_error"])} for r in read_tsv(cv_path) if r.get("cv_error")]
    sm = (_find(d, "samples.txt") or [None])[0]
    samples = [l.strip() for l in open(sm)] if sm else []
    Q = {}
    for f in _find(d, "K*.Q"):
        k = int(re.search(r"K(\d+)\.Q$", f).group(1))
        Q[k] = np.loadtxt(f, ndmin=2)
    best = min(cv, key=lambda r: r["cv_error"])["K"] if cv else None
    return {"cv": cv, "samples": samples, "Q": Q, "best_K": best}


# ----------------------------------------------------------------------------- TreeMix
def _tips(newick):
    return sorted(set(re.findall(r"([^(),:;\s]+):", newick)))


def _read_cov(path):
    with gzip.open(path, "rt") as fh:
        fh.readline()  # header line
        rows = [l.split() for l in fh if l.strip()]
    names = [r[0] for r in rows]
    M = np.array([[float(x) for x in r[1:]] for r in rows])
    order = np.argsort(names)
    return [names[i] for i in order], M[np.ix_(order, order)]


def treemix_models(d):
    models = []
    for llf in _find(d, "m*.llik"):
        stem = llf[:-5]
        m = int(re.search(r"m(\d+)\.llik$", llf).group(1))
        ll = None
        with open(llf) as fh:
            for line in fh:
                if "Exiting" in line:
                    ll = float(line.strip().split(":")[-1])
        ve = None
        if os.path.exists(stem + ".cov.gz") and os.path.exists(stem + ".modelcov.gz"):
            _, C = _read_cov(stem + ".cov.gz")
            _, MC = _read_cov(stem + ".modelcov.gz")
            iu = np.triu_indices_from(C, 1)
            resid = C[iu] - MC[iu]
            ve = float(1 - np.var(resid) / np.var(C[iu])) if np.var(C[iu]) > 0 else None
        migs, tree = [], None
        if os.path.exists(stem + ".treeout.gz"):
            with gzip.open(stem + ".treeout.gz", "rt") as fh:
                tree = fh.readline().strip()
                for line in fh:
                    f = line.split()
                    if len(f) >= 6:
                        def num(x):
                            # TreeMix writes tiny p-values as e.g. "<2.22507e-308"
                            if x in ("NA", "nan", ""):
                                return None
                            try:
                                return float(x.lstrip("<>"))
                            except ValueError:
                                return None
                        migs.append({"m": m, "weight": num(f[0]), "jackknife_weight": num(f[1]), "se": num(f[2]),
                                     "p_value": num(f[3]), "from": ",".join(_tips(f[4])),
                                     "to": ",".join(_tips(f[5]))})
        models.append({"m": m, "loglik": ll, "variance_explained": ve, "tree": tree, "migrations": migs,
                       "stem": stem})
    models.sort(key=lambda x: x["m"])
    return models


def best_treemix(models, threshold=0.998):
    """Smallest m explaining >= 99.8% of variance (Pickrell & Pritchard 2012), else the largest."""
    if not models:
        return None
    for md in models:
        if md["variance_explained"] is not None and md["variance_explained"] >= threshold:
            return md
    return models[-1]


def treemix_layout(stem):
    """Return (tip/internal node coords, tree segments, migration arrows) from .vertices/.edges."""
    vf, ef = stem + ".vertices.gz", stem + ".edges.gz"
    if not (os.path.exists(vf) and os.path.exists(ef)):
        return None
    V = {}
    with gzip.open(vf, "rt") as fh:
        for line in fh:
            f = line.split()
            V[f[0]] = {"name": f[1], "root": f[2] == "ROOT", "mig": f[3] == "MIG", "tip": f[4] == "TIP"}
    children, plen, migs = {}, {}, []
    with gzip.open(ef, "rt") as fh:
        for line in fh:
            f = line.split()
            a, b, ln, w, kind = f[0], f[1], float(f[2]), float(f[3]), f[4]
            if kind == "MIG":
                migs.append((a, b, w))
            else:
                children.setdefault(a, []).append(b)
                plen[b] = ln
    root = next(k for k, v in V.items() if v["root"])
    x, y = {root: 0.0}, {}
    tips = []

    def walk(n):
        for c in children.get(n, []):
            x[c] = x[n] + plen.get(c, 0.0)
            walk(c)
        if not children.get(n):
            y[n] = len(tips)
            tips.append(n)
        else:
            y[n] = float(np.mean([y[c] for c in children[n]]))
    walk(root)
    segs = [(x[p], y[p], x[c], y[c]) for p, cs in children.items() for c in cs]
    labels = [(x[t], y[t], V[t]["name"]) for t in tips]
    arrows = [(x[a], y[a], x[b], y[b], w) for a, b, w in migs if a in x and b in x]
    return {"segments": segs, "labels": labels, "arrows": arrows}
