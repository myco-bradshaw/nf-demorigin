#!/usr/bin/env python3
"""Do the best GADMA topologies of different population sets tell one consistent story?

Each set's best rooted tree is broken into rooted triplets (ab|c: a and b share an ancestor that c
does not). Triplets from all sets are combined with the BUILD algorithm (Aho et al. 1981), which
returns a rooted supertree when the triplets are compatible and fails when they are not. When they
conflict, the triplets responsible are named: direct conflicts (the same three populations resolved
differently by two sets) and triplets whose removal alone makes the rest compatible. The check is
repeated with only well-supported triplets (topology support >= 4 in CLAIC/AIC units), because a
conflict between weakly supported topologies is expected noise rather than a contradiction.

With a compatible supertree and divergence times on one scale, times are also checked for order: a
pair that the supertree places inside a smaller clade must split more recently than a pair joined
higher up, even when the two pairs come from different sets.

Used by make_report.py; can be run alone on summary JSONs:
    trio_consistency.py --summaries *.summary.json
"""
import argparse
import itertools
import json
import sys

from demorigin_version import VERSION  # noqa: E402,F401

SUPPORTED = 4.0


# --------------------------------------------------------------------------- trees
def parse_newick(nwk):
    """Rooted topology only (no branch lengths needed) -> nested tuples of leaf names."""
    s = nwk.strip().rstrip(";")
    pos = 0

    def node():
        nonlocal pos
        if s[pos] == "(":
            pos += 1
            kids = [node()]
            while s[pos] == ",":
                pos += 1
                kids.append(node())
            assert s[pos] == ")", f"bad newick: {nwk}"
            pos += 1
            while pos < len(s) and s[pos] not in ",)":   # internal label / branch length
                pos += 1
            return tuple(kids)
        start = pos
        while pos < len(s) and s[pos] not in ",():;":
            pos += 1
        name = s[start:pos]
        if pos < len(s) and s[pos] == ":":
            while pos < len(s) and s[pos] not in ",)":
                pos += 1
        return name.strip()
    return node()


def leaves(t):
    return [t] if isinstance(t, str) else [x for k in t for x in leaves(k)]


def clusters(t):
    out = []

    def rec(n):
        if isinstance(n, str):
            return frozenset([n])
        c = frozenset().union(*[rec(k) for k in n])
        out.append(c)
        return c
    rec(t)
    return out


def triplets_of(tree):
    """All rooted triplets ((a, b), c) displayed by a tree (a < b)."""
    cl = clusters(tree)
    lv = sorted(leaves(tree))
    out = []
    for a, b, c in itertools.combinations(lv, 3):
        for x, y, z in ((a, b, c), (a, c, b), (b, c, a)):
            if any(x in k and y in k and z not in k for k in cl):
                out.append((tuple(sorted((x, y))), z))
                break
    return out


def build(taxa, trips):
    """Aho et al. BUILD. Returns a nested-tuple supertree, or None if the triplets are incompatible."""
    taxa = sorted(taxa)
    if len(taxa) == 1:
        return taxa[0]
    if len(taxa) == 2:
        return tuple(taxa)
    ts = set(taxa)
    rel = [t for t in trips if t[0][0] in ts and t[0][1] in ts and t[1] in ts]
    parent = {x: x for x in taxa}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for (a, b), _ in rel:
        parent[find(a)] = find(b)
    comps = {}
    for x in taxa:
        comps.setdefault(find(x), []).append(x)
    if len(comps) == 1:
        return None
    kids = []
    for comp in sorted(comps.values()):
        sub = build(comp, rel)
        if sub is None:
            return None
        kids.append(sub)
    return tuple(kids)


def _internal(t):
    return [] if isinstance(t, str) else [k for c in t for k in [c] + _internal(c) if not isinstance(k, str)]


def to_newick(t):
    return t if isinstance(t, str) else "(" + ",".join(to_newick(k) for k in t) + ")"


def trip_str(t):
    return f"{t[0][0]},{t[0][1]}|{t[1]}"


# --------------------------------------------------------------------------- check
def check(best_sets, time_rows=None):
    """best_sets: [{"set_id", "newick", "support" (delta to best alternative topology or None)}].
    time_rows: rows of split_timeline (pair 'a|b', set_id, split_time, ci95_low, ci95_high, comparable)."""
    trips = []
    for b in best_sets:
        try:
            tree = parse_newick(b["newick"])
        except Exception:
            continue
        for t in triplets_of(tree):
            trips.append({"set_id": b["set_id"], "triplet": t, "support": b.get("support")})
    taxa = sorted({x for r in trips for x in (*r["triplet"][0], r["triplet"][1])})
    rows = []
    for r in trips:
        sup = r["support"]
        rows.append({"set_id": r["set_id"], "triplet": trip_str(r["triplet"]),
                     "topology_support": sup,
                     "support_level": ("untested (one topology fitted)" if sup is None else
                                       "strong" if sup > 10 else "moderate" if sup >= SUPPORTED else "weak"),
                     "conflicts_with": "", "removal_restores_compatibility": ""})
    summary = {"n_sets": len(best_sets), "n_triplets": len(trips), "taxa": taxa}
    if not trips:
        summary["verdict"] = "no three-population topologies to compare"
        return rows, summary, []

    def compatible(subset):
        tx = sorted({x for r in subset for x in (*r["triplet"][0], r["triplet"][1])})
        return build(tx, [r["triplet"] for r in subset]) is not None if tx else True

    # direct conflicts: same three populations resolved differently
    for i, r in enumerate(trips):
        key = frozenset((*r["triplet"][0], r["triplet"][1]))
        others = [f"{q['set_id']}:{trip_str(q['triplet'])}" for q in trips
                  if q is not r and frozenset((*q["triplet"][0], q["triplet"][1])) == key and q["triplet"] != r["triplet"]]
        rows[i]["conflicts_with"] = "; ".join(others)
    sup_tree = build(taxa, [r["triplet"] for r in trips])
    summary["compatible"] = sup_tree is not None
    if sup_tree is not None:
        summary["supertree"] = to_newick(sup_tree) + ";"
    else:
        for i in range(len(trips)):
            rows[i]["removal_restores_compatibility"] = compatible(trips[:i] + trips[i + 1:])
    strong = [r for r in trips if r["support"] is not None and r["support"] >= SUPPORTED]
    summary["n_supported"] = len(strong)
    summary["compatible_supported_only"] = compatible(strong) if strong else None
    if summary["compatible_supported_only"] and strong:
        tx = sorted({x for r in strong for x in (*r["triplet"][0], r["triplet"][1])})
        summary["supertree_supported_only"] = to_newick(build(tx, [r["triplet"] for r in strong])) + ";"

    # divergence-time order against the supertree
    order_rows = []
    if sup_tree is not None and time_rows:
        cl = clusters(sup_tree)

        def mrca_cluster(a, b):
            c = [k for k in cl if a in k and b in k]
            return min(c, key=len) if c else None
        tr = [r for r in time_rows if str(r.get("comparable")) in ("True", "true", "1", "yes")]
        for r1, r2 in itertools.combinations(tr, 2):
            if r1["set_id"] == r2["set_id"]:
                continue
            p1, p2 = r1["pair"].split("|"), r2["pair"].split("|")
            c1, c2 = mrca_cluster(*p1), mrca_cluster(*p2)
            if c1 is None or c2 is None or c1 == c2:
                continue
            if c1 < c2:
                young, old = r1, r2
            elif c2 < c1:
                young, old = r2, r1
            else:
                continue
            ty, to = float(young["split_time"]), float(old["split_time"])
            if ty <= to:
                status = "consistent"
            else:
                lo_y, hi_o = float(young.get("ci95_low") or "nan"), float(old.get("ci95_high") or "nan")
                status = ("INCONSISTENT (CIs exclude the expected order)" if lo_y == lo_y and hi_o == hi_o and lo_y > hi_o
                          else "reversed point estimates (CIs overlap or missing)")
            order_rows.append({"younger_pair": young["pair"], "younger_set": young["set_id"], "younger_time": ty,
                               "older_pair": old["pair"], "older_set": old["set_id"], "older_time": to,
                               "status": status})
    summary["time_order_checks"] = len(order_rows)
    summary["time_order_violations"] = sum(1 for r in order_rows if r["status"] != "consistent")

    # verdict
    if sup_tree is not None:
        poly = any(not isinstance(n, str) and len(n) > 2 for n in [sup_tree] + _internal(sup_tree))
        v = (f"The best topologies of all {len(best_sets)} population sets are compatible: they combine into "
             f"one rooted tree {summary['supertree'].rstrip(';')}"
             + (" (multifurcations are populations no single set fitted together, so their order is untested)"
                if poly else "") + ".")
    else:
        culprits = sorted({f"{r['set_id']}:{r['triplet']}" for r in rows if r["removal_restores_compatibility"] is True})
        direct = sorted({f"{r['set_id']}:{r['triplet']}" for r in rows if r["conflicts_with"]})
        v = ("The best topologies of the population sets CONFLICT: no single rooted tree contains them all. "
             + (f"Directly conflicting resolutions: {', '.join(direct)}. " if direct else "")
             + (f"Dropping any one of {', '.join(culprits)} restores compatibility. " if culprits else
                "No single topology explains the conflict. ")
             + ("With well-supported topologies only (support >= 4) they are compatible"
                + (f": {summary.get('supertree_supported_only')}" if summary.get("supertree_supported_only") else "")
                + " — the conflict involves weakly supported fits."
                if summary["compatible_supported_only"] else
                "The conflict remains among well-supported topologies — gene flow, admixed populations or "
                "pooled populations are likely; see the f-statistics and TreeMix."
                if summary["compatible_supported_only"] is False else
                "No set has a well-supported topology (support >= 4, or only one topology was fitted), so the "
                "conflict cannot be weighed — fit all topologies (--topologies all) before reading it as real."))
    if order_rows:
        nv = summary["time_order_violations"]
        bad = [r for r in order_rows if r["status"].startswith("INCONSISTENT")]
        v += (f" Divergence times across sets follow the supertree's nesting in all {len(order_rows)} comparisons."
              if nv == 0 else
              f" Divergence times: {nv} of {len(order_rows)} cross-set comparisons are out of order"
              + (f", {len(bad)} with non-overlapping CIs" if bad else " (CIs overlap or are missing)") + ".")
    summary["verdict"] = v
    return rows, summary, order_rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--summaries", nargs="+", required=True)
    ap.add_argument("--version", action="version", version=VERSION)
    a = ap.parse_args()
    best = {}
    for p in a.summaries:
        d = json.load(open(p))
        sid = d.get("set_id")
        ll = d.get("model_loglik") or d.get("logLL_model_loglik") or -1e300
        if sid and d.get("newick") and (sid not in best or ll > best[sid][1]):
            best[sid] = (d["newick"], ll)
    rows, summ, _ = check([{"set_id": k, "newick": v[0], "support": None} for k, v in best.items()])
    print(json.dumps(summ, indent=2))
    for r in rows:
        print(r)
    sys.exit(0)


if __name__ == "__main__":
    main()
