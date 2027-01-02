"""DIYABC Random Forest steps (bin/diyabc_*.py): the histories, the data files, the simulator's binary table, the verdict's
wording, and both new sections in the report and the workbook. The simulator itself is not needed."""
import csv
import itertools as it
import json
import os
import re
import struct
import sys

import numpy as np
import pytest

from conftest import run_script

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "bin"))
import diyabc_forest as df  # noqa: E402
import diyabc_prepare as dp  # noqa: E402
import diyabc_summary as ds  # noqa: E402
import make_report as mr  # noqa: E402

FIX = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "data", "report_fixture"))


def parents(lines):
    """{lineage: (time, lineage it came from)} of a history without a second arrival"""
    return {int(m[3]): (m[1], int(m[2])) for x in lines for m in [re.fullmatch(r"(\w+) merge (\d+) (\d+)", x)] if m}


def splits_first(lines, regions, source=1):
    """The region whose line leaves the others' before they part, by name of the time at which each pair of regions joins"""
    par = parents(lines)
    older = {"b2": 0, "b3": 0, "b1": 1, "c1": 1, "t0": 2}

    def up(x):
        path = [(x, -1)]
        while path[-1][0] in par and path[-1][0] != source:
            t, p = par[path[-1][0]]
            path.append((p, max(older[t], path[-1][1])))
        return dict(reversed(path))
    join = {}
    for i, j in it.combinations(regions, 2):
        x, y = up(i), up(j)
        join[i, j] = min(max(x[c], y[c]) for c in set(x) & set(y))
    late = min(join, key=join.get)
    assert sorted(join.values())[0] < sorted(join.values())[1]
    return (set(regions) - set(late)).pop()


def test_route_claims_hold_whoever_founded_whom():
    p = dp.routes("Src", ["A", "B", "C"])
    names = [s["name"] for s in p["scenarios"]]
    claims = {}
    for s in p["scenarios"]:
        claims.setdefault(s["group"], []).append(s)
    assert len(names) == len(set(names)) and p["question"] == "route"
    assert {g: len(x) for g, x in claims.items()} == {"A branched off first": 6, "B branched off first": 6, "C branched off first": 6,
                                                      "All at about the same time": 1, "More than one arrival": 7}
    for n, r in enumerate("ABC", 2):
        group = claims[f"{r} branched off first"]
        assert all(splits_first(s["lines"], [2, 3, 4]) == n for s in group), r
        # direct foundings, in which every region takes its turn as the first one reached, and spread through unsampled places
        assert {s["name"].split(" > ")[1].split(",")[0] for s in group} == {"A", "B", "C", "an unsampled place"}
    assert "Src > A > B > C" in names and "Src > B, which founded A, then C" in names
    first = p["scenarios"][names.index("Src > A > B > C")]["lines"]
    assert first[0] == "N1 N2 N3 N4" and first[5:] == ["b2-db varNe 4 NF4", "b2 merge 3 4", "b1-db varNe 3 NF3", "b1 merge 2 3",
                                                       "t0-db varNe 2 NF2", "t0 merge 1 2"]
    assert {x.split()[0] for x in claims["All at about the same time"][0]["lines"] if " merge 5 " in x} == {"b1"}
    assert all(len([1 for _, p_ in parents(s["lines"]).values() if p_ == 1]) > 1 for s in claims["More than one arrival"])


@pytest.mark.parametrize("regions", [["A", "B"], ["A", "B", "C"]])
def test_a_second_arrival_is_added_to_every_claim(regions):
    once, both = dp.routes("Src", regions), dp.routes("Src", regions, "B")
    added = [s for s in both["scenarios"] if s["name"] not in {x["name"] for x in once["scenarios"]}]
    assert {s["group"] for s in added} == {s["group"] for s in both["scenarios"]} and len(added) == len({s["group"] for s in added})
    for s in added:
        split, = [x for x in s["lines"] if "split" in x]
        _, _, n, again, first, share = split.split()
        assert n == "3" and share == "ra" and again == ("1" if s["group"] == "More than one arrival" else str(len(regions) + 2))
        size = s["lines"][0].split()
        assert size[int(first) - 1] == "N3"                         # the first arrival's line is a population of its own
        assert any(x.endswith(f"varNe {first} NF3") for x in s["lines"]) and not any(x.endswith("varNe 3 NF3") for x in s["lines"])
        assert all(int(x) <= len(size) for l in s["lines"] if "merge" in l for x in l.split()[2:])
    if len(regions) == 2:                                           # two regions have no order of branching
        assert {s["group"] for s in both["scenarios"]} == {"One arrival", "More than one arrival"}


def test_origin_claims():
    p = dp.origins("Src", ["A", "B", "C"])
    assert p["question"] == "origin"
    assert [s["group"] for s in p["scenarios"]] == ["Origin near Src", "Origin near the regions", "Origin near the regions", "Origin elsewhere"]
    near, back, crash, other = (parents(s["lines"]) for s in p["scenarios"])
    assert near[5] == ("t0", 1) and back[1] == crash[1] == ("t0", 5) and other[5] == ("t0", 6) and other[1] == ("tA", 6)
    assert all({x[i][1] for i in (2, 3, 4)} == {5} for x in (near, back, crash, other))      # every region from the same ancestor
    lines = p["scenarios"][2]["lines"]
    assert "tc-db varNe 5 NFU" in lines and "tc varNe 5 NP" in lines and {"tc<t0", "b2<tc", "b4<t0"} <= set(p["conditions"])


@pytest.mark.parametrize("p", [dp.routes("S", ["A", "B"]), dp.routes("S", ["A", "B", "C"], "C"), dp.origins("S", ["A", "B"])])
def test_every_prior_and_condition_is_used(p):
    words = [set(re.findall(r"[A-Za-z_]\w*", " ".join(s["lines"]))) for s in p["scenarios"]]
    defined = [a for a, _ in p["priors"]]
    assert len(defined) == len(set(defined)) and set().union(*words) - {"sample", "merge", "varNe", "split"} == set(defined)
    assert all(any(set(c.split("<")) <= w for w in words) for c in p["conditions"])
    # whatever is founded at a time leaves before its founder does: a later one never outlives the line it came from
    for s, w in zip(p["scenarios"], words):
        if "split" in w:
            continue
        par = parents(s["lines"])
        for child, (t, parent) in par.items():
            if parent in par and par[parent][0] != t:
                assert f"{t}<{par[parent][0]}" in p["conditions"], (s["name"], t, par[parent][0])


def test_scenarios_file_round_trip_and_errors(tmp_path):
    p = dp.routes("Src", ["A", "B", "C"], "C")
    f = tmp_path / "s.txt"
    f.write_text(dp.scenarios_text(p))
    q = dp.read_scenarios(f)
    assert q["populations"] == p["populations"] and q["priors"] == p["priors"] and q["conditions"] == p["conditions"]
    assert [(s["group"], s["name"], s["lines"]) for s in q["scenarios"]] == [(s["group"], s["name"], s["lines"]) for s in p["scenarios"]]
    for bad, msg in (("NF4 N LU[100,20000,0,0]\n", "does not define"), ("0 sample 4\n", "must sample each")):
        f.write_text(dp.scenarios_text(p).replace(bad, "", 1))
        with pytest.raises(SystemExit, match=msg):
            dp.read_scenarios(f)


@pytest.fixture(scope="module")
def prepared(tmp_path_factory):
    """12 diploids and a haploid in Src, A and B; Src0 is old; A3 was flagged as mixed."""
    d = tmp_path_factory.mktemp("diy")
    rng = np.random.default_rng(2)
    names = [f"{p}{i}" for p in ("Src", "A", "B") for i in range(4)] + ["B4"]
    ref = ["A\tG", "A\tC", "C\tT", "G\tT"]
    with open(d / "in.vcf", "w") as fh:
        fh.write("##x\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(names + ["OUT0"]) + "\n")
        for i in range(5000):
            f = rng.uniform(.15, .85)
            g = ["/".join(str(int(x)) for x in rng.random(2) < f) for _ in names[:-1]] + [str(int(rng.random() < f)), "0/0"]
            if i % 7 == 0:
                g[1] = "./."
            fh.write(f"c1\t{1 + 1000 * i}\t.\t{ref[i % 4]}\t.\t.\t.\tGT:DP\t" + "\t".join(x + ":9" for x in g) + "\n")
    (d / "pm.txt").write_text("".join(f"{n}\t{n.rstrip('0123456789')}\n" for n in names + ["OUT0"]))
    (d / "years.csv").write_text("sample,year\nSrc0,1904\nA1,2001\n")
    (d / "hap.json").write_text('{"flagged": {"A3": "mixed", "B1": "inbred"}}')
    run_script("diyabc_prepare.py", "--vcf", d / "in.vcf", "--popmap", d / "pm.txt", "--source", "Src", "--regions", "A,B",
               "--sample-years", d / "years.csv", "--haplotype-checks", d / "hap.json", "--drop", "B0", "--min-distance", "2000",
               "--max-snps", "1200", "--out", d)
    return d


def test_runs_data_and_header(prepared):
    plan = json.load(open(prepared / "plan.json"))
    assert plan["runs"] == ["main", "no_old_specimens", "no_damage_type_snps", "no_mixed_specimens", "without_chosen_samples"]
    gone = {"main": set(), "no_old_specimens": {"Src0"}, "no_mixed_specimens": {"A3"}, "without_chosen_samples": {"B0"}}
    for r in plan["runs"]:
        run = json.load(open(prepared / "runs" / r / "run.json"))
        assert set(run["samples"]) == {"B4"} | {f"{p}{i}" for p in ("Src", "A", "B") for i in range(4)} - gone.get(r, set())
        lines = open(prepared / "runs" / r / "obs.snp").read().splitlines()
        assert lines[0] == "<NM=1.0NF> <MAF=0.05>" and lines[1].split()[:3] == ["IND", "SEX", "POP"]
        n = run["snps"]
        assert 1000 <= n <= 1200 and all(len(l.split()) == n + 3 for l in lines[1:])
        # one sample is haploid, so every genome copy is a row of its own
        assert set(lines[1].split()[3:]) == {"H"} and len(lines) - 2 == 2 * (len(run["samples"]) - 1) + 1
        assert set(" ".join(l.split(" ", 3)[3] for l in lines[2:]).split()) <= {"0", "1", "9"}
    h = open(prepared / "runs" / "main" / "headerRF.txt").read()
    stats = dp.statistics(3)
    k = sum(len(z) for _, z in stats)
    n = len(plan["priors"])
    assert f"{n} parameters and {k} summary statistics" in h and "a3<tg\nDRAW UNTIL\n" in h
    assert "6 scenarios: " + " ".join(str(len(s["lines"])) for s in plan["scenarios"]) + " " in h
    assert [float(w) for w in re.findall(r"^scenario \d+ \[([\d.]+)\]", h, re.M)] == pytest.approx([1 / 6] * 6, abs=1e-5)      # 3 histories for either claim
    assert h.rstrip().splitlines()[-1].split()[:3] == ["scenario", "N1", "N2"] and len(h.rstrip().splitlines()[-1].split()) == 1 + n + k


def test_damage_type_run_holds_only_transversions(prepared):
    # A/G and C/T sites are every other line of the VCF: with 2 kb spacing, main keeps one kind only by chance of the start
    p = run_script("diyabc_prepare.py", "--vcf", prepared / "in.vcf", "--popmap", prepared / "pm.txt", "--source", "Src", "--regions", "A,B",
                   "--min-distance", "0", "--max-snps", "5000", "--out", prepared / "all")
    assert "main" in p.stdout
    a, b = (json.load(open(prepared / "all" / "runs" / r / "run.json"))["snps"] for r in ("main", "no_damage_type_snps"))
    assert 0.4 * a < b < 0.6 * a


def test_original_regions_when_a_refinement_left_one_out(prepared):
    refined = prepared / "refined.txt"
    refined.write_text("".join(l for l in open(prepared / "pm.txt") if not l.startswith("B")))
    args = ["diyabc_prepare.py", "--vcf", prepared / "in.vcf", "--popmap", refined, "--source", "Src", "--regions", "A,B", "--main-only",
            "--min-distance", "2000", "--out", prepared / "reg"]
    assert "No sample of B" in run_script(*args, check=False).stderr
    run_script(*args, "--region-popmap", prepared / "pm.txt")
    assert "do not include B" in json.load(open(prepared / "reg" / "plan.json"))["note"]


def test_prepare_says_what_is_wrong(prepared):
    base = ["diyabc_prepare.py", "--vcf", prepared / "in.vcf", "--popmap", prepared / "pm.txt", "--out", prepared / "bad"]
    for extra, msg in ((["--source", "Nowhere", "--regions", "A,B"], "No sample of Nowhere"), (["--source", "Src", "--regions", "A"], "two or three"),
                       (["--source", "Src", "--regions", "A,OUT"], "at least 2 per population"),
                       (["--source", "Src", "--regions", "A,B", "--min-distance", "100000"], "usable SNPs")):
        p = run_script(*base, *extra, check=False)
        assert p.returncode != 0 and msg in p.stderr, (msg, p.stderr)


def write_table(d, sc, X, npar=(3, 4)):
    with open(d / "reftableRF.bin", "wb") as fh:
        fh.write(struct.pack("<2i", len(sc), 2) + struct.pack("<2i", *(int((sc == k).sum()) for k in (1, 2))) + struct.pack("<2i", *npar)
                 + struct.pack("<i", X.shape[1]))
        for k, x in zip(sc, X):
            fh.write(struct.pack("<i", k) + struct.pack(f"<{npar[k - 1]}f", *range(npar[k - 1])) + struct.pack(f"<{len(x)}f", *x))


def test_reftable_is_read_as_the_simulator_writes_it(tmp_path):
    sc, X = np.array([1, 2, 2, 1]), np.arange(20, dtype=float).reshape(4, 5)
    write_table(tmp_path, sc, X)
    (tmp_path / "statobsRF.txt").write_text(" a b c d e\n 1 2 3 4 5\n")
    got = df.read_reftable(tmp_path)
    assert (got[0] == sc).all() and np.allclose(got[1], X) and got[2].shape == (4, 4) and got[2][1, 3] == 3 and (got[3] == [1, 2, 3, 4, 5]).all()


def test_forest_picks_the_history_the_data_came_from(tmp_path):
    pytest.importorskip("pyabcranger")
    rng = np.random.default_rng(4)
    sc = np.repeat([1, 2], 400)
    X = rng.normal(size=(800, 6))
    X[sc == 2, 0] += 3
    write_table(tmp_path, sc, X)
    (tmp_path / "statobsRF.txt").write_text("h\n" + " ".join(["3"] + ["0.1"] * 5) + "\n")
    (tmp_path / "run.json").write_text('{"id": "main"}')
    (tmp_path / "plan.json").write_text(json.dumps({"groups": ["A first", "B first"], "scenarios": [{"group": "A first"}, {"group": "B first"}]}))
    run_script("diyabc_forest.py", "--run", tmp_path, "--plan", tmp_path / "plan.json", "--trees", "200", "--out", tmp_path / "f.json")
    r = json.load(open(tmp_path / "f.json"))
    assert r["group"]["winner"] == 1 and r["group"]["votes"][1] > .8 and r["group"]["probability"] > .8 and r["fit"]["good"]
    assert r["group"]["as_low_if_true"][0] < .1


PLAN = {"question": "route", "source": "Src", "regions": ["A", "B"], "populations": ["Src", "A", "B"], "groups": ["A first", "B first"], "runs": ["main", "no_old_specimens"], "custom": False,
        "min_distance": 4000, "min_maf": 0.05, "scenarios": [{"group": "A first", "name": "Src > A > B"}, {"group": "A first", "name": "Src > A + B"},
                                                             {"group": "B first", "name": "Src > B > A"}]}


def result(rid, votes, prob, low, good=True):
    g = {"votes": votes, "winner": int(np.argmax(votes)), "probability": prob, "accuracy": [.9, .9], "as_low_if_true": low}
    s = {"votes": [.4, .35, .25], "winner": 0, "probability": .5, "accuracy": [.5] * 3, "as_low_if_true": [.5] * 3}
    return {"id": rid, "why": "x", "snps": 9000, "specimens": {"Src": 5, "A": 5, "B": 5}, "simulations": 36000, "statistics": 60, "trees": 1000,
            "group": g, "scenario": s, "fit": {"good": good, "outside": .02, "as_far": .4}, "points": [[[0, 0], [1, 1]], [[2, 1]]], "data_point": [0, 1]}


@pytest.mark.parametrize("runs, level, said", [
    ([result("main", [.9, .1], .97, [.6, .002]), result("no_old_specimens", [.8, .2], .85, [.5, .004])], "well supported", "rules out 'B first'"),
    ([result("main", [.9, .1], .97, [.6, .002]), result("no_old_specimens", [.6, .4], .70, [.3, .2])], "favoured", "A first: favoured"),
    ([result("main", [.9, .1], .97, [.6, .002]), result("no_old_specimens", [.4, .6], .70, [.3, .2])], "unresolved", "the runs disagree"),
    ([result("main", [.6, .4], .60, [.6, .3])], "unresolved", "only 60% in the main run (probability 0.60)"),
    ([result("main", [.55, .45], .89, [.6, .3])], "unresolved", "only 55% in the main run"),
    ([result("main", [.9, .1], .97, [.6, .0], good=False)], "unresolved", "cannot reproduce the data in any run"),
])
def test_verdict_levels(runs, level, said):
    text, got, winner, ruled = ds.findings(PLAN, runs)
    words = " ".join(t for _, t in text)
    assert got == level and said in words
    assert (winner is None) == (level == "unresolved")
    if level == "favoured":
        assert ruled == []                       # not ruled out in every run


def test_report_and_workbook_show_both_steps(prepared, tmp_path):
    openpyxl = pytest.importorskip("openpyxl")
    hap, diy, out = tmp_path / "hap", tmp_path / "diy", tmp_path / "out"
    for d in (hap, diy, out):
        d.mkdir()
    (diy / "plan.json").write_text(json.dumps(PLAN))
    for r in (result("main", [.9, .1], .97, [.6, .002]), result("no_old_specimens", [.8, .2], .85, [.5, .004])):
        (diy / f"{r['id']}.forest.json").write_text(json.dumps(r))
    run_script("diyabc_summary.py", "--plan", diy / "plan.json", "--runs", *sorted(diy.glob("*.forest.json")), "--out", diy / "diyabc")
    # the origin question beside it, from its own runs
    groups = ["Origin near Src", "Origin near the regions", "Origin elsewhere"]
    (tmp_path / "plan2.json").write_text(json.dumps({**PLAN, "question": "origin", "groups": groups, "runs": ["main"],
                                                     "scenarios": [{"group": g, "name": g} for g in groups]}))
    r = result("main", [.85, .02, .13], .96, [.6, .001, .3])
    r["scenario"], r["points"] = r["group"], [[[0, 0]], [[1, 1]], [[2, 2]]]
    r["group"]["accuracy"] = [.8] * 3
    (tmp_path / "main.forest.json").write_text(json.dumps(r))
    run_script("diyabc_summary.py", "--plan", tmp_path / "plan2.json", "--runs", tmp_path / "main.forest.json", "--out", diy / "diyabc_origin")
    run_script("haplotype_checks.py", "--vcf", prepared / "in.vcf", "--popmap", prepared / "pm.txt", "--out", hap / "haplotype")
    run_script("make_report.py", "--coords", os.path.join(FIX, "coords.csv"), "--haplotype-dir", hap, "--diyabc-dir", diy, "--outdir", out)
    page = (out / "demorigin_report.html").read_text()
    assert "Origin (DIYABC Random Forest)" in page and page.count("steady migration can make the wrong one") == 1
    for s in ("Order of branching and number of arrivals (DIYABC Random Forest)", "Haplotype checks: crashes and founding events", "A first: well supported"):
        assert s in page
    assert "GADMA fits ranked" not in page and "· DIYABC Random Forest" in page       # no GADMA in this run
    rows = list(csv.DictReader(open(out / "summary_verdicts.tsv"), delimiter="\t"))
    for s in ("rules out 'B first'", "Origin near Src: favoured", "rules out 'origin near the regions'"):
        assert any(r["section"] == "Answers" and s in r["finding"] for r in rows), s
    assert any("a place nobody sampled whose population is much like it" in r["finding"] for r in rows)
    assert any(r["section"].startswith("Caveats") and "compares only the histories" in r["finding"] for r in rows)
    ver = tmp_path / "v.yml"
    ver.write_text('"X:DIYABC_FOREST":\n    pyabcranger: 0.0.72\n"X:DIYABC_BUILD":\n    diyabc: e377beb\n"X:HAPLOTYPE_CHECKS":\n    haplotype_checks: 1\n')
    info = tmp_path / "run.json"
    info.write_text(json.dumps({"params": {"diyabc_source": "Src", "diyabc_regions": "A,B", "diyabc_test_origin": "true", "diyabc_simulations": "36000", "diyabc_max_snps": "10000",
                                           "diyabc_min_maf": "0.05", "diyabc_min_distance": "4000", "diyabc_trees": "1000"}}))
    run_script("export_results.py", "--versions", ver, "--run-info", info, "--report-dir", out, "--outdir", tmp_path)
    wb = openpyxl.load_workbook(tmp_path / "demorigin_results.xlsx")
    assert {"DIYABC_claims", "DIYABC_histories", "DIYABC_runs", "DIYABC_origin", "DIYABC_origin_histories", "DIYABC_origin_runs", "Haplotype_specimens", "Haplotype_pop_pairs"} <= set(wb.sheetnames)
    text = (tmp_path / "software_methods.md").read_text()
    assert "one or more than one arrival of A, B from the side of Src" in text and "the common ancestor of A, B came from Src" in text
    assert "36,000 data sets" in text and "Collin F.-D." in text
    assert mr.load_findings(None, "x.json", out)["findings"] == []
