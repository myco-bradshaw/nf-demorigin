"""v1.23: population refinement between runs, convergence gating, origin grid widening."""
import csv
import os
import subprocess
import sys

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "bin"))


def write_tsv(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    cols = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def rows(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def fake_run(tmp_path):
    """A finished run: Antilles with three lineages (two related samples in L1),
    USA with four single-sample lineages, Asia one lineage."""
    res = tmp_path / "results"
    pm = {"A1": "Antilles", "A2": "Antilles", "A3": "Antilles", "A4": "Antilles", "A5": "Antilles", "A6": "Antilles",
          "A7": "Antilles", "U1": "USA", "U2": "USA", "U3": "USA", "U4": "USA",
          "S1": "Asia", "S2": "Asia", "S3": "Asia", "S4": "Asia", "O1": "OUT", "O2": "OUT"}
    (tmp_path / "popmap.txt").write_text("".join(f"{s}\t{p}\n" for s, p in pm.items()))
    (tmp_path / "coords.csv").write_text("population,latitude,longitude\nAntilles,18,-72\nUSA,30,-90\nAsia,20,100\n")
    write_tsv(res / "structure" / "introductions_regions.tsv", [
        {"snp_set": "all", "region": "Antilles", "n_samples": 7, "split_support": 0.78,
         "evidence": "moderate: more than one lineage"},
        {"snp_set": "all", "region": "USA", "n_samples": 4, "split_support": 1.0,
         "evidence": "strong: more than one lineage"},
        {"snp_set": "all", "region": "Asia", "n_samples": 4, "split_support": 0.1,
         "evidence": "consistent with one lineage"}])
    write_tsv(res / "structure" / "introductions_lineages.tsv", [
        {"lineage": "Antilles_L1", "region": "Antilles", "n_samples": 3, "samples": "A1 A2 A3", "source": "Asia"},
        {"lineage": "Antilles_L2", "region": "Antilles", "n_samples": 3, "samples": "A4 A5 A6", "source": "Asia"},
        {"lineage": "Antilles_L3", "region": "Antilles", "n_samples": 1, "samples": "A7", "source": "Asia"},
        {"lineage": "USA_L1", "region": "USA", "n_samples": 1, "samples": "U1", "source": "Antilles_L2"},
        {"lineage": "USA_L2", "region": "USA", "n_samples": 1, "samples": "U2", "source": "Antilles_L2"},
        {"lineage": "USA_L3", "region": "USA", "n_samples": 1, "samples": "U3", "source": "Antilles_L2"},
        {"lineage": "USA_L4", "region": "USA", "n_samples": 1, "samples": "U4", "source": "Asia"}])
    write_tsv(res / "vcf_sample_qc" / "qc" / "sample_qc.tsv", [
        {"sample": s, "population": p, "status": "keep", "reason": "",
         "related_group": {"A2": "A3", "A3": "A2"}.get(s, "")} for s, p in pm.items()])
    return res


def refine(tmp_path, *extra):
    res = fake_run(tmp_path)
    out = tmp_path / "ref" / "refined"
    p = subprocess.run([sys.executable, os.path.join(ROOT, "scripts", "refine_populations.py"), "--results", res,
                        "--popmap", tmp_path / "popmap.txt", "--pop-coords", tmp_path / "coords.csv",
                        "--outgroup", "OUT", "--out", out, *extra], capture_output=True, text=True)
    assert p.returncode == 0, p.stdout + p.stderr
    return out


def test_refine_splits_lineages_and_drops_small_ones(tmp_path):
    out = refine(tmp_path)
    s = {r["sample"]: r for r in rows(f"{out}_samples.tsv")}
    # Antilles split at moderate evidence; L1 has 3 samples but two are relatives -> 2 < 3: left out
    assert s["A4"]["new_population"] == "Antilles_L2" and s["A4"]["action"] == "relabelled"
    assert s["A1"]["action"] == "excluded" and "relatives" in s["A1"]["reason"]
    assert s["A7"]["action"] == "excluded"
    # USA: four single-sample lineages -> no USA population in the models
    assert all(s[u]["action"] == "excluded" for u in ("U1", "U2", "U3", "U4"))
    assert s["S1"]["new_population"] == "Asia" and s["S1"]["action"] == "unchanged"
    assert s["O1"]["new_population"] == "OUT"
    pops = {r["population"] for r in rows(f"{out}_populations.tsv")}
    assert pops == {"Antilles_L2", "Asia"}
    coords = open(f"{out}_pop_coords.csv").read()
    assert "Antilles_L2,18,-72" in coords            # region coordinates without --sample-coords
    md = open(f"{out}.md").read()
    assert "A4: Antilles → **Antilles_L2**" in md and "--refine_populations" in md
    pm = open(f"{out}_popmap.txt").read()
    assert "U1" not in pm and "A5\tAntilles_L2" in pm


def test_refine_options(tmp_path):
    # keep relatives, two samples are enough, never split the Antilles, leave Asia out
    out = refine(tmp_path, "--no-remove-relatives", "--min-samples", "2", "--keep-regions", "Antilles",
                 "--drop-regions", "Asia")
    s = {r["sample"]: r for r in rows(f"{out}_samples.tsv")}
    assert s["A1"]["new_population"] == "Antilles" and s["A1"]["action"] == "unchanged"
    assert s["S1"]["action"] == "excluded" and "drop-regions" in s["S1"]["reason"]
    # strong evidence threshold: the Antilles (moderate) stay whole
    out2 = refine(tmp_path, "--split-evidence", "strong")
    s2 = {r["sample"]: r for r in rows(f"{out2}_samples.tsv")}
    assert s2["A1"]["new_population"] == "Antilles"


def test_report_lists_population_changes(tmp_path):
    import make_report as mr
    out = refine(tmp_path)
    qc = {"samples": [{"sample": "A3", "population": "Antilles", "status": "removed", "reason": "related to A2 (r up to 0.38)"}]}
    rws, notes, h = mr.population_changes(f"{out}_samples.tsv", qc)
    txt = " ".join(n for n, _ in notes)
    assert "Antilles_L2 = A4, A5, A6" in txt and "Left out:" in txt and "U1 (USA" in txt
    assert "Related samples removed by the QC" in txt and "A3" in txt
    assert any(r["action"] == "removed by QC" for r in rws)
    assert "Population changes in this run" in h


def test_status_needs_repeats_and_optimum():
    import make_report as mr
    mr.MIN_REPEATS_AGREE = 3
    ok = {"repeat_convergence": {"n_repeats": 30, "n_at_best": 3}}
    assert mr.run_status(ok, {"convergence": {"converged": True}}) == []
    few = {"repeat_convergence": {"n_repeats": 10, "n_at_best": 2}}
    assert mr.run_status(few, {}) and "need 3" in mr.run_status(few, {})[0]
    assert mr.run_status(ok, {"convergence": {"converged": False}})          # Godambe: not at an optimum
    # re-optimisation that reached an optimum (Godambe CIs at the re-optimised point) counts as converged
    assert mr.run_status(ok, {"convergence": {"converged": False}, "refit": {"method": "Godambe (re-optimised)"}}) == []
    assert mr.run_status({"repeat_convergence": {"n_repeats": 1, "n_at_best": 1}}, {})


def test_grid_widens_until_the_optimum_is_inside():
    import demorigin_tools as dt
    coords = {"A": (40.0, -100.0), "B": (41.0, -95.0), "C": (39.0, -90.0)}
    target = (38.0, -65.0)                   # 25 degrees east of the populations: outside the first grid
    pick = lambda glat, glon, D: int(np.argmin(dt.haversine(glat, glon, *target)))   # noqa: E731
    glat, glon, D, best, gi = dt.grid_search(coords, list(coords), 0.5, 5.0, 40.0, pick)
    assert gi["widenings"] >= 1 and not gi["on_grid_edge"]
    assert abs(glat[best] - target[0]) < 2 and abs(glon[best] - target[1]) < 2
    # never widened with margin_max 0: stays on the edge and says so
    _, _, _, _, gi0 = dt.grid_search(coords, list(coords), 0.5, 5.0, 0, pick)
    assert gi0["widenings"] == 0 and gi0["on_grid_edge"]


def test_collapsed_bootstrap_interval_is_flagged():
    import demorigin_tools as dt
    import make_report as mr
    ci = dt._ci([(i, 39.011, -67.145) for i in range(20)])
    assert ci["degenerate"]
    lat, lon = mr.origin_ci_cells(dict(ci, bootstrap_on_grid_edge=1.0), True)
    assert lat.startswith("not estimable") and "100%" in lat
    ci2 = dt._ci([(i, 39 + i * 0.1, -67) for i in range(20)])
    assert not ci2["degenerate"] and mr.origin_ci_cells(ci2, False)[0] == ci2["lat"]


def test_refine_finds_the_outgroup_itself(tmp_path):
    # the outgroup is the population the introductions did not assess: kept as it is, even with 2 samples
    res = fake_run(tmp_path)
    out = tmp_path / "o" / "x"
    p = subprocess.run([sys.executable, os.path.join(ROOT, "scripts", "refine_populations.py"), "--results", res,
                        "--popmap", tmp_path / "popmap.txt", "--pop-coords", tmp_path / "coords.csv", "--out", out],
                       capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    s = {r["sample"]: r for r in rows(f"{out}_samples.tsv")}
    assert s["O1"]["new_population"] == "OUT" and s["O2"]["action"] == "unchanged"


def test_refine_without_coordinates(tmp_path):
    """Data without coordinates (--skip_origin) can be refined too: the new populations just get none."""
    res = fake_run(tmp_path)
    out = tmp_path / "ref" / "refined"
    p = subprocess.run([sys.executable, os.path.join(ROOT, "scripts", "refine_populations.py"), "--results", res,
                        "--popmap", tmp_path / "popmap.txt", "--outgroup", "OUT", "--out", out], capture_output=True, text=True)
    assert p.returncode == 0, p.stdout + p.stderr
    assert (tmp_path / "ref" / "refined_pop_coords.csv").read_text().split() == ["population,latitude,longitude"]
    assert "Antilles_L2" in (tmp_path / "ref" / "refined_popmap.txt").read_text()
