"""1.26: review fixes (pilot projection without --max_cpus, versions normalisation)."""
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "bin"))
mr = pytest.importorskip("make_report")


def _pilot_run(hours=2.0, cpus=4):
    return {"run_id": "A-B-C__A-B-C", "model_id": "m", "gadma_runtime_seconds": hours * 3600, "gadma_cpus": cpus,
            "repeat_convergence": {"n_repeats": 4, "n_at_best": 3, "tolerance_logL": 1.0, "gap_to_second": 5.0,
                                   "best_loglik": -100.0}}


def test_pilot_projection_on_one_machine_uses_its_cpus():
    _, notes = mr.pilot_summary([_pilot_run()], {}, full_fits=30, max_cpus=16)
    proj = [n for n in notes if n.startswith("Projected full run")][0]
    # 16 CPUs / 4 per fit = 4 fits at a time: 30 x 2 h / 4 = 15 h (not 60 h as if one fit at a time)
    assert "≈ 15.0 h wall time on this machine, 4 fit(s) at a time (16 CPUs)" in proj
    assert "240 CPU-hours" in proj


def test_pilot_projection_on_a_cluster_is_per_job():
    _, notes = mr.pilot_summary([_pilot_run()], {}, full_fits=30, max_cpus=0)
    proj = [n for n in notes if n.startswith("Projected full run")][0]
    assert "every fit is its own job" in proj and "≈ 2.0 h here" in proj and "wall time on this machine" not in proj
