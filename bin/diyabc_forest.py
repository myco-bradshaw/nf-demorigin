#!/usr/bin/env python3
"""
diyabc_forest.py - which history do the simulations support? (random forest; runs beside the simulator)

Reads one run's simulations (reftableRF.bin) and the real data's statistics (statobsRF.txt), and with abcranger
(Collin et al. 2021, after Pudlo et al. 2016) grows classification forests for two questions: which GROUP of histories
(e.g. which region was colonised first), and which single history.

For each group it reports
  votes            share of trees choosing it
  probability      that the winning group is right (regression forest on the classification error; only for the winner)
  accuracy         how often simulations of this group are recognised as such
  as_low_if_true   share of this group's own simulations that got as few votes as the real data gives it: near 0 means
                   the data would hardly ever look like this if the group were true
and whether the simulations can reproduce the real data at all (fit): the share of statistics outside the simulated range,
and the share of the winning group's simulations lying as far from the centre as the data (first 12 principal axes).

    diyabc_forest.py --run runs/main --plan plan.json --threads 4 --out main.forest.json
"""
import argparse
import json
import os
import struct
import sys

import numpy as np

from demorigin_version import VERSION

MAX_OUTSIDE, MIN_AS_FAR = 0.10, 0.01        # the fit is accepted within these limits
AXES = 12


def read_reftable(d):
    """(scenario, statistics, parameters) per simulation and the real data's statistics."""
    with open(os.path.join(d, "reftableRF.bin"), "rb") as fh:
        b = fh.read()
    o = 0

    def ints(n):
        nonlocal o
        v = struct.unpack_from(f"<{n}i", b, o)
        o += 4 * n
        return v
    nrec, ns = ints(2)
    ints(ns)
    npar = ints(ns)
    nstat, = ints(1)
    sc, X, P = np.zeros(nrec, int), np.zeros((nrec, nstat)), np.zeros((nrec, max(npar)))
    for r in range(nrec):
        k, = ints(1)
        sc[r] = k
        P[r, :npar[k - 1]] = np.frombuffer(b, "<f4", npar[k - 1], o)
        o += 4 * npar[k - 1]
        X[r] = np.frombuffer(b, "<f4", nstat, o)
        o += 4 * nstat
    with open(os.path.join(d, "statobsRF.txt")) as fh:
        obs = np.array([x for x in fh if x.strip()][-1].split(), float)
    if len(obs) != nstat:
        sys.exit(f"{d}: {len(obs)} statistics for the data but {nstat} for the simulations")
    return sc, X, P, obs


def forest(label, X, P, obs, trees, threads, seed):
    """Votes, probability of the winner, accuracy and as_low_if_true per class (labels 1..K)."""
    import pyabcranger
    K = int(label.max())
    # abcranger reads these arrays in place, column by column: they must be Fortran-ordered and outlive the call
    Xf, Pf, lab, ob = np.asfortranarray(X), np.asfortranarray(P), label.astype(float), np.ascontiguousarray(obs)
    table = pyabcranger.reftable(len(lab), [int((label == k + 1).sum()) for k in range(K)], [P.shape[1]] * K,
                                 [f"p{i}" for i in range(P.shape[1])], [f"s{i}" for i in range(X.shape[1])], Xf, Pf, lab)
    r = pyabcranger.modelchoice(table, ob, f"--ntree {trees} --threads {threads} --seed {seed}", True)
    votes = np.ravel(r.votes).astype(float)[:K]
    votes /= votes.sum()
    conf = np.array(r.confusion_matrix, float)[:K, :K]
    oob = np.array(r.oob_votes, float)[:, :K]
    share = oob / np.maximum(oob.sum(1, keepdims=True), 1)
    return {"votes": votes.tolist(), "winner": int(votes.argmax()), "probability": float(np.ravel(r.post_proba_all)[int(votes.argmax())]),
            "accuracy": (conf.diagonal() / np.maximum(conf.sum(1), 1)).tolist(),
            "as_low_if_true": [float((share[label == k + 1, k] <= votes[k]).mean()) for k in range(K)]}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", required=True, help="folder with reftableRF.bin, statobsRF.txt and run.json")
    ap.add_argument("--plan", required=True)
    ap.add_argument("--trees", type=int, default=1000)
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--out", required=True)
    ap.add_argument("--version", action="version", version=VERSION)
    a = ap.parse_args()
    with open(a.plan) as fh:
        plan = json.load(fh)
    with open(os.path.join(a.run, "run.json")) as fh:
        res = json.load(fh)
    sc, X, P, obs = read_reftable(a.run)
    use = np.isfinite(X).all(0) & np.isfinite(obs)
    use &= X.std(0) > 0
    X, obs = X[:, use], obs[use]
    group_of = np.array([plan["groups"].index(s["group"]) + 1 for s in plan["scenarios"]])
    g = group_of[sc - 1]
    res.update(simulations=len(sc), statistics=int(use.sum()), trees=a.trees)
    res["scenario"] = forest(sc, X, P, obs, a.trees, a.threads, a.seed)
    if len(plan["groups"]) > 1 and len(plan["groups"]) < len(plan["scenarios"]):
        res["group"] = forest(g, X, P, obs, a.trees, a.threads, a.seed)
    elif len(plan["groups"]) == len(plan["scenarios"]):
        res["group"] = res["scenario"]
    else:
        res["group"] = {"votes": [1.0], "winner": 0, "probability": 1.0, "accuracy": [1.0], "as_low_if_true": [1.0]}

    mean, sd = X.mean(0), X.std(0)
    Z, zo = (X - mean) / sd, (obs - mean) / sd
    _, D, V = np.linalg.svd(Z, full_matrices=False)
    k = min(AXES, len(D))
    scale = D[:k] / len(Z) ** 0.5
    Y, yo = Z @ V[:k].T / scale, zo @ V[:k].T / scale
    mine = g == res["group"]["winner"] + 1
    far = float(((Y[mine] ** 2).sum(1) >= (yo ** 2).sum()).mean())
    lo, hi = np.percentile(X, [0.5, 99.5], axis=0)
    outside = float(((obs < lo) | (obs > hi)).mean())
    res["fit"] = {"good": bool(far >= MIN_AS_FAR and outside <= MAX_OUTSIDE), "outside": outside, "as_far": far}
    rng = np.random.default_rng(a.seed)
    res["points"] = [[np.round(p[:2], 3).tolist() for p in Y[rng.permutation(np.flatnonzero(g == i + 1))[:500]]]
                     for i in range(len(plan["groups"]))]
    res["data_point"] = np.round(yo[:2], 3).tolist()
    with open(a.out, "w") as fh:
        json.dump(res, fh)
    w = res["group"]
    print(f"{res['id']}: {plan['groups'][w['winner']]} ({100 * w['votes'][w['winner']]:.0f}% of votes, probability {w['probability']:.2f}); "
          f"fit {'good' if res['fit']['good'] else 'POOR'}")


if __name__ == "__main__":
    main()
