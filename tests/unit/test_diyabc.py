"""DIYABC Random Forest steps (bin/diyabc_*.py): the histories, the data files, the simulator's binary table, the verdict's
wording, and both new sections in the report and the workbook. The simulator itself is not needed."""
import csv
import json
import os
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


def test_histories_are_balanced_and_in_time_order():
    p = dp.histories("Src", ["A", "B", "C"], "C")
    names = [s["name"] for s in p["scenarios"]]
    assert len(names) == len(set(names)) == 9
    assert {s["group"] for s in p["scenarios"]} == {"A first", "B first", "C first"}
    assert "Src > A > B > C, then A > C again" in names and "Src > C > B > A, then A > C again" in names
    assert p["conditions"] == ["t2<t1", "t1<t0", "ta<t2"]
    first = p["scenarios"][names.index("Src > A > B > C")]["lines"]
    assert first[0] == "N1 N2 N3 N4" and first[5:] == ["t2-db varNe 4 NF4", "t2 merge 3 4", "t1-db varNe 3 NF3", "t1 merge 2 3",
                                                       "t0-db varNe 2 NF2", "t0 merge 1 2"]
    again = p["scenarios"][names.index("Src > A > B > C, then A > C again")]["lines"]
    assert again[5] == "ta split 4 2 5 ra" and "t2 merge 3 5" in again      # the first arrival's lineage is a population of its own
    two = dp.histories("Src", ["A", "B"])
    assert [s["name"] for s in two["scenarios"]] == ["Src > A > B", "Src > B > A"] and two["conditions"] == ["t1<t0"]


def test_scenarios_file_round_trip_and_errors(tmp_path):
    p = dp.histories("Src", ["A", "B", "C"], "C")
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
    assert f"8 parameters and {k} summary statistics" in h and "2 scenarios: 8 8 " in h and "t1<t0\nDRAW UNTIL\n" in h
    assert h.rstrip().splitlines()[-1].split()[:3] == ["scenario", "N1", "N2"] and len(h.rstrip().splitlines()[-1].split()) == 1 + 8 + k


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


PLAN = {"populations": ["Src", "A", "B"], "groups": ["A first", "B first"], "runs": ["main", "no_old_specimens"], "custom": False,
        "min_distance": 4000, "min_maf": 0.05, "scenarios": [{"group": "A first", "name": "Src > A > B"}, {"group": "A first", "name": "Src > A + B"},
                                                             {"group": "B first", "name": "Src > B > A"}]}


def result(rid, votes, prob, low, good=True):
    g = {"votes": votes, "winner": int(np.argmax(votes)), "probability": prob, "accuracy": [.9, .9], "as_low_if_true": low}
    s = {"votes": [.4, .35, .25], "winner": 0, "probability": .5, "accuracy": [.5] * 3, "as_low_if_true": [.5] * 3}
    return {"id": rid, "why": "x", "snps": 9000, "specimens": {"Src": 5, "A": 5, "B": 5}, "simulations": 36000, "statistics": 60, "trees": 1000,
            "group": g, "scenario": s, "fit": {"good": good, "outside": .02, "as_far": .4}, "points": [[[0, 0], [1, 1]], [[2, 1]]], "data_point": [0, 1]}


@pytest.mark.parametrize("runs, level, said", [
    ([result("main", [.9, .1], .97, [.6, .002]), result("no_old_specimens", [.8, .2], .85, [.5, .004])], "well supported", "rules out B first"),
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
    run_script("haplotype_checks.py", "--vcf", prepared / "in.vcf", "--popmap", prepared / "pm.txt", "--out", hap / "haplotype")
    run_script("make_report.py", "--coords", os.path.join(FIX, "coords.csv"), "--haplotype-dir", hap, "--diyabc-dir", diy, "--outdir", out)
    page = (out / "demorigin_report.html").read_text()
    for s in ("Order of colonisation (DIYABC Random Forest)", "Haplotype checks: crashes and founding events", "A first: well supported"):
        assert s in page
    assert "GADMA fits ranked" not in page and "DIYABC Random Forest + ψ/TDOA" in page       # no GADMA in this run
    rows = list(csv.DictReader(open(out / "summary_verdicts.tsv"), delimiter="\t"))
    assert any(r["section"] == "Answers" and "rules out B first" in r["finding"] for r in rows)
    assert any(r["section"].startswith("Caveats") and "compares only the histories" in r["finding"] for r in rows)
    ver = tmp_path / "v.yml"
    ver.write_text('"X:DIYABC_FOREST":\n    pyabcranger: 0.0.72\n"X:DIYABC_BUILD":\n    diyabc: e377beb\n"X:HAPLOTYPE_CHECKS":\n    haplotype_checks: 1\n')
    info = tmp_path / "run.json"
    info.write_text(json.dumps({"params": {"diyabc_source": "Src", "diyabc_regions": "A,B", "diyabc_simulations": "36000", "diyabc_max_snps": "10000",
                                           "diyabc_min_maf": "0.05", "diyabc_min_distance": "4000", "diyabc_trees": "1000"}}))
    run_script("export_results.py", "--versions", ver, "--run-info", info, "--report-dir", out, "--outdir", tmp_path)
    wb = openpyxl.load_workbook(tmp_path / "demorigin_results.xlsx")
    assert {"DIYABC_claims", "DIYABC_histories", "DIYABC_runs", "Haplotype_specimens", "Haplotype_pop_pairs"} <= set(wb.sheetnames)
    text = (tmp_path / "software_methods.md").read_text()
    assert "every order in which A, B can be colonised from Src" in text and "36,000 data sets" in text and "Collin F.-D." in text
    assert mr.load_findings(None, "x.json", out)["findings"] == []
