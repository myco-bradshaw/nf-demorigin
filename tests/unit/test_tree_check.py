"""bin/tree_check.py: the tree read from a joint spectrum before any fit, and how the report words it."""
import json
import os
import sys

import numpy as np

from conftest import run_script

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "bin"))
import make_report as mr  # noqa: E402
import tree_check as tc  # noqa: E402

POPS = ["A", "B", "C"]


def spectrum(first="C", n=6, private=0.0):
    """Spectrum of a tree in which `first` splits off first: the other two share one drifted frequency."""
    rng = np.random.default_rng(3)
    S = np.zeros((n + 1,) * 3)
    k = POPS.index(first)
    clip = lambda v: np.clip(v, 0.0, 1.0)   # noqa: E731
    for _ in range(6000):
        root = rng.beta(0.5, 0.8)
        mid = clip(root + rng.normal(0, 0.18))
        p = [clip(mid + rng.normal(0, 0.05)) for _ in range(3)]
        p[k] = clip(root + rng.normal(0, 0.18))
        S[tuple(rng.binomial(n, q) for q in p)] += 1
    if private:                                  # false singletons in B only (errors, DNA damage)
        S[0, 1, 0] += private * S.sum()
    return S


def boots(S, k=30):
    rng = np.random.default_rng(5)
    return [rng.poisson(S).astype(float) for _ in range(k)]


def write_fs(S, path, folded=False):
    m = np.zeros(S.shape, int)
    m.flat[0] = m.flat[-1] = 1
    with open(path, "w") as fh:
        fh.write(" ".join(map(str, S.shape)) + (" folded " if folded else " unfolded ")
                 + " ".join(f'"{p}"' for p in POPS) + "\n")
        fh.write(" ".join(repr(float(x)) for x in S.flat) + "\n" + " ".join(map(str, m.flat)) + "\n")


def test_each_tree_is_recognised():
    for first in POPS:
        S = spectrum(first)
        rows, s = tc.check(S, boots(S), POPS)
        assert (s["status"], s["first"], s["keep_first"]) == ("clear", first, [first])
        assert s["support"] == 1.0 and sorted(s["closest_pair"]) == sorted(set(POPS) - {first})
        assert [r["pair"] for r in rows if r["closest"] == "yes"] == ["|".join(s["closest_pair"])]


def test_mislabelled_ancestral_alleles_do_not_change_the_tree():
    S = spectrum("A")
    S = 0.9 * S + 0.1 * S[::-1, ::-1, ::-1]
    assert tc.check(S, boots(S), POPS)[1]["keep_first"] == ["A"]


def test_errors_in_one_population_give_a_conflict_not_a_wrong_tree():
    S = spectrum("C", private=0.6)
    s = tc.check(S, boots(S), POPS)[1]
    assert s["first"] == "B" and s["support_difference"] == 1.0      # difference alone would be fooled
    assert s["first_by_shared"] == "C"
    assert s["status"] == "conflict" and s["keep_first"] == POPS


def test_split_bootstraps_keep_every_tree():
    S = spectrum("C")
    half = boots(S, 10) + [b.transpose(2, 1, 0) for b in boots(S, 10)]
    s = tc.check(S, half, POPS)[1]
    assert s["status"] == "unclear" and s["keep_first"] == POPS
    assert tc.check(S, [], POPS)[1]["status"] == "no bootstrap"
    assert tc.check(np.zeros((3, 3, 3)), [], POPS)[1]["keep_first"] == POPS


def test_command_line_and_folded_spectrum(tmp_path):
    S = spectrum("B")
    fold = lambda x: x + x[::-1, ::-1, ::-1]   # noqa: E731
    (tmp_path / "b").mkdir()
    write_fs(fold(S), tmp_path / "s.fs", folded=True)
    for i, b in enumerate(boots(S, 20)):
        write_fs(fold(b), tmp_path / "b" / f"boot_{i:03d}.fs", folded=True)
    run_script("tree_check.py", "--fs", tmp_path / "s.fs", "--bootstrap", tmp_path / "b", "--set-id", "A-B-C",
               "--out", tmp_path / "A-B-C")
    s = json.load(open(tmp_path / "A-B-C.tree_check.json"))
    assert (s["status"], s["first"], s["folded"], s["support_shared"]) == ("clear", "B", True, None)
    rows = mr.read_tsv(tmp_path / "A-B-C.tree_check.tsv")
    assert len(rows) == 3 and rows[0]["shared_derived"] == ""


def summary(**kw):
    return {"A-B-C": {"set_id": "A-B-C", "status": "clear", "first": "C", "closest_pair": ["A", "B"], "support": 1.0,
                      "n_bootstrap": 100, "f4_first": 0.0, "f4_first_z": 0.1, "fst_closest": 0.2, **kw}}


def runs(*firsts):
    return [{"set_id": "A-B-C", "ancestral_lineage": f} for f in firsts]


def test_report_wording():
    note = lambda t, r, best, status=None: mr.tree_check_notes(t, r, {"A-B-C": best} if best else {}, status)   # noqa: E731
    every = runs("A", "B", "C")
    (txt, kind), = note(summary(), every, every[2])
    assert kind == "answer" and "GADMA's best fit has the same tree" in txt
    (txt, kind), = note(summary(), every, every[0])
    assert kind == "caveat" and "DISAGREE" in txt
    # a set whose fits are not interpreted still gets the check, but no comparison
    (txt, kind), = note(summary(), every, every[0], {"A-B-C": ["repeats disagree"]})
    assert kind == "answer" and "GADMA" not in txt
    (txt, kind), = note(summary(), runs("C"), runs("C")[0])
    assert kind == "answer" and "its likelihood was not used to choose it" in txt
    (txt, kind), = note(summary(), runs("A"), runs("A")[0])
    assert kind == "caveat" and "does NOT support" in txt
    (txt, kind), = note(summary(status="conflict", note="the two statistics disagree"), every, every[0])
    assert kind == "caveat" and "cannot decide" in txt
    kinds = [k for _, k in note(summary(f4_first=-0.01, f4_first_z=-6.0, fst_closest=0.02, barely_distinct=True),
                                every, every[2])]
    assert kinds == ["answer", "note", "note"]
    assert mr.load_tree_checks(None) == ([], {})
