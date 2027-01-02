#!/usr/bin/env python3
"""
diyabc_summary.py - one answer from all DIYABC Random Forest runs, with what it rests on

A claim (which region branched off first, or where the populations come from) is
  well supported   the same group wins every run, every run's simulations can reproduce the data, and the winner has at least
                   80% of the votes and a probability of 0.95 in the main run, 70% and 0.80 in the others
  favoured         the same group wins every run that fits, with at least 70% of the votes and a probability of 0.80 in the main run
  unresolved       otherwise
Votes count beside the probability because the probability is too optimistic when the votes are split: in held-out simulations,
winners with under 60% of the votes were right 46% of the time where their mean probability was 74% (24 cases).
An origin is never called more than favoured: the three leave such similar data that few simulations are told apart with certainty.
A group is ruled out when, in every run that fits, fewer than 1% of its own simulations got as few votes as the data gives it.

    diyabc_summary.py --plan plan.json --runs *.forest.json --out diyabc
writes OUT_groups.tsv, OUT_histories.tsv, OUT_runs.tsv, OUT_summary.json (findings in words) and OUT_summary.png.
"""
import argparse
import csv
import json

import numpy as np

from demorigin_version import VERSION

ASKED = {"route": "the order of branching", "origin": "the origin"}     # the built-in questions; own histories have neither
SURE, LIKELY = (0.80, 0.95), (0.70, 0.80)       # (share of votes, probability)
RULED_OUT = 0.01
INK, MUTED = "#1f2933", "#7b8794"
SERIES = ("#c2410c", "#2563eb", "#0f766e", "#7c3aed", "#b45309", "#be185d", "#4d7c0f", "#1f2933")


def write_tsv(path, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def listed(x):
    x = [str(v) for v in x]
    return x[0] if len(x) == 1 else ", ".join(x[:-1]) + " and " + x[-1] if x else ""


def quoted(claim):
    return f"'{claim[0].lower() + claim[1:] if claim.startswith(('All ', 'More ', 'One ', 'Origin ')) else claim}'"


def judge(runs, key):
    """(level, winner index) for the votes under key ('group' or 'scenario')."""
    fit = [r for r in runs if r["fit"]["good"]]
    main = runs[0]
    win = main[key]["winner"]
    if not main["fit"]["good"] or any(r[key]["winner"] != win for r in fit):
        return "unresolved", win
    def reaches(r, limits):
        return r[key]["votes"][win] >= limits[0] and r[key]["probability"] >= limits[1]
    if reaches(main, SURE) and all(reaches(r, LIKELY) for r in fit) and len(fit) == len(runs):
        return "well supported", win
    return ("favoured" if reaches(main, LIKELY) else "unresolved"), win


def findings(plan, runs):
    out, groups, sc, asked = [], plan["groups"], plan["scenarios"], plan.get("question")
    fit = [r for r in runs if r["fit"]["good"]]
    n = f"{len(runs)} run{'s' if len(runs) > 1 else ''}"

    def per_run(key, i, what):
        return listed([f"{r[key][what][i] if what == 'votes' else r[key][what]:.0%} ({r['id']})" for r in runs])
    if not fit:
        return [("caveat", "DIYABC: the simulated histories cannot reproduce the data in any run, so their votes say nothing. Write histories "
                           "that differ more (--diyabc_scenarios).")], "unresolved", None, []
    level, win = judge(runs, "group")
    if asked == "origin" and level == "well supported":
        level = "favoured"                       # in simulations even such an origin was right only about 8 times in 10
    if len(groups) > 1:
        if level == "unresolved":
            wins = {}
            for r in runs:
                wins.setdefault(groups[r["group"]["winner"]], []).append(r["id"])
            text = (f"the runs disagree ({'; '.join(f'{g}: ' + listed(v) for g, v in wins.items())})" if len(wins) > 1 else
                    f"{quoted(groups[win])} gets most votes, but only {runs[0]['group']['votes'][win]:.0%} in the main run (probability "
                    f"{runs[0]['group']['probability']:.2f})")
            out.append(("answer", f"DIYABC does not settle {ASKED.get(asked, 'which claim holds')}: {text}."))
        else:
            out.append(("answer", f"DIYABC, {groups[win]}: {level}. Votes {per_run('group', win, 'votes')}; probability of being right "
                                  f"{runs[0]['group']['probability']:.2f} in the main run ({n})."))
    ruled = [i for i in range(len(groups)) if i != win and all(r["group"]["as_low_if_true"][i] < RULED_OUT for r in fit)]
    if ruled:
        few = max(r["group"]["as_low_if_true"][i] for r in fit for i in ruled)
        out.append(("answer", f"DIYABC rules out {listed([quoted(groups[i]) for i in ruled])}: among histories simulated that way, at most {few:.1%} get "
                              f"as few votes as the data gives {'it' if len(ruled) == 1 else 'them'}."))
    if len(sc) > len(groups):
        lev, w = judge(runs, "scenario")
        p = runs[0]["scenario"]["probability"]
        if lev == "unresolved" and asked in ASKED:
            pass                                 # the claims are the answer; the single histories are in their table
        elif lev == "unresolved":
            top = np.argsort(runs[0]["scenario"]["votes"])[::-1][:3]
            out.append(("answer", "DIYABC does not settle the exact route. Most votes in the main run: "
                                  + "; ".join(f"{sc[i]['name']} ({runs[0]['scenario']['votes'][i]:.0%})" for i in top) + "."))
        else:
            out.append(("answer", f"DIYABC, exact route {sc[w]['name']}: {lev} (votes {per_run('scenario', w, 'votes')}; probability {p:.2f})."))
    bad = [r for r in runs if not r["fit"]["good"]]
    if bad:
        out.append(("caveat", f"DIYABC's simulations do not reproduce the data in {listed([r['id'] for r in bad])}; those votes are not used."))
    if asked == "origin":
        out.append(("caveat", f"DIYABC, origin: 'near {plan['source']}' means {plan['source']} or a place nobody sampled whose population is much "
                              "like it. It sees which side lost least diversity, not where on the map the ancestors lived, and is the weaker of the two "
                              "tests: in simulations a favoured origin was right about 8 times in 10. Weigh it with the other evidence on the origin."))
    elif asked == "route":
        out.append(("caveat", "DIYABC, order of branching: 'branched off first' says whose line separated first, not which region was reached "
                              "first or which founded another. Places nobody sampled may lie in between; histories with and without them "
                              "count for the same claim."))
    out.append(("caveat", "DIYABC compares only the histories it was given, and assumes that no migration went on for long after a population was "
                          "founded: steady migration can make the wrong one look best. Its times and sizes are relative, not dates."))
    if plan.get("note"):
        out.append(("note", plan["note"]))
    return out, level, (groups[win] if level != "unresolved" else None), [groups[i] for i in ruled]


def draw(path, plan, runs):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False, "axes.labelcolor": INK, "text.color": INK,
                         "axes.edgecolor": MUTED, "xtick.color": INK, "ytick.color": INK})
    G = plan["groups"]
    col = {g: SERIES[i % len(SERIES)] for i, g in enumerate(G)}
    fig, axes = plt.subplots(2, len(runs), figsize=(max(7, 3.7 * len(runs)), 1.9 + 0.32 * len(G) * 1.6 + 3.3), layout="constrained",
                             squeeze=False, gridspec_kw={"height_ratios": [max(1.0, .42 * len(G)), 3]})
    for j, r in enumerate(runs):
        ax = axes[0][j]
        v = [100 * x for x in r["group"]["votes"]]
        ax.barh(range(len(G)), v, color=[col[g] for g in G], height=.62)
        for i, x in enumerate(v):
            ax.text(x + 1.5, i, f"{x:.0f}%", va="center")
        ax.set_yticks(range(len(G)), G if j == 0 else [""] * len(G))
        ax.set_ylim(len(G) - .4, -.6)
        ax.set_xlim(0, 115)
        ax.set_xticks([0, 50, 100])
        ax.set_xlabel("% of votes")
        ax.set_title(r["id"].replace("_", " "), loc="left", fontsize=11)
        ax = axes[1][j]
        for i, g in enumerate(G):
            p = np.array(r["points"][i], float).reshape(-1, 2)
            ax.scatter(p[:, 0], p[:, 1], s=7, color=col[g], alpha=.35, lw=0, marker="os^Dv<>p"[i % 8], label=f"simulated: {g}")
        ax.scatter(*r["data_point"], marker="*", s=230, color="black", ec="white", lw=.8, zorder=5, label="the data")
        ax.set_xticks([])
        ax.set_yticks([])
        ax.margins(.05)
        ax.set_xlabel("statistics, axis 1" + ("" if r["fit"]["good"] else "   (does not fit)"))
        if j == 0:
            ax.set_ylabel("statistics, axis 2")
    h, lab = axes[1][0].get_legend_handles_labels()
    leg = fig.legend(h, lab, loc="outside lower center", ncols=min(4, len(lab)), frameon=False, markerscale=1.4, fontsize=9)
    for x in leg.legend_handles:
        x.set_alpha(1)
    fig.savefig(path, dpi=160)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--plan", required=True)
    ap.add_argument("--runs", nargs="+", required=True)
    ap.add_argument("--out", default="diyabc")
    ap.add_argument("--version", action="version", version=VERSION)
    a = ap.parse_args()
    with open(a.plan) as fh:
        plan = json.load(fh)
    runs = []
    for p in a.runs:
        with open(p) as fh:
            runs.append(json.load(fh))
    runs.sort(key=lambda r: plan["runs"].index(r["id"]))
    text, level, winner, ruled = findings(plan, runs)
    write_tsv(a.out + "_groups.tsv", [
        {"run": r["id"], "group": g, "votes_pct": round(100 * r["group"]["votes"][i], 1),
         "probability": round(r["group"]["probability"], 3) if i == r["group"]["winner"] else "",
         "recognised_pct": round(100 * r["group"]["accuracy"][i], 1),
         "as_low_if_true_pct": round(100 * r["group"]["as_low_if_true"][i], 2)} for r in runs for i, g in enumerate(plan["groups"])])
    write_tsv(a.out + "_histories.tsv", [
        {"run": r["id"], "group": s["group"], "history": s["name"], "votes_pct": round(100 * r["scenario"]["votes"][i], 1),
         "probability": round(r["scenario"]["probability"], 3) if i == r["scenario"]["winner"] else "",
         "recognised_pct": round(100 * r["scenario"]["accuracy"][i], 1)} for r in runs for i, s in enumerate(plan["scenarios"])])
    write_tsv(a.out + "_runs.tsv", [
        {"run": r["id"], "what": r["why"], "snps": r["snps"], **{f"specimens_{p}": n for p, n in r["specimens"].items()},
         "simulations": r["simulations"], "fits_the_data": "yes" if r["fit"]["good"] else "no",
         "statistics_outside_pct": round(100 * r["fit"]["outside"], 1), "simulations_as_unusual_pct": round(100 * r["fit"]["as_far"], 1)}
        for r in runs])
    with open(a.out + "_summary.json", "w") as fh:
        json.dump({"level": level, "winner": winner, "ruled_out": ruled, "groups": plan["groups"], "populations": plan["populations"],
                   "question": plan.get("question"), "custom": plan["custom"], "simulations": runs[0]["simulations"], "statistics": runs[0]["statistics"], "trees": runs[0]["trees"],
                   "snps": runs[0]["snps"], "min_distance": plan["min_distance"], "min_maf": plan["min_maf"],
                   "histories": len(plan["scenarios"]), "runs": [r["id"] for r in runs], "findings": text}, fh, indent=1)
    draw(a.out + "_summary.png", plan, runs)
    print("\n".join(t for _, t in text))


if __name__ == "__main__":
    main()
