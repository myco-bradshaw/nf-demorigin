"""Monte Carlo dating of split times (make_report.date_splits) and fit-quality flags (fit_issues)."""
import math

import pytest

import make_report as mr


def row(t=1000.0, lo=math.nan, hi=math.nan, units="generations (absolute: ...)", mode="absolute", issues=""):
    return {"pair": "A|B", "set_id": "S", "split_time": t, "ci95_low": lo, "ci95_high": hi,
            "units_mode": mode, "time_units": units, "fit_issues": issues}


def test_fixed_rates_no_ci_is_exact():
    r = row()
    mr.date_splits([r], mu=1e-8, g=2.0, sampling_year=2000, threshold_year=1492)
    assert r["years_low"] == pytest.approx(2000) and r["years_high"] == pytest.approx(2000)
    assert (r["calendar_from"], r["calendar_to"]) == (0, 0) and r["p_after_threshold"] == 0.0


def test_rate_range_is_log_uniform():
    # mu 0.5x-2x of the assumed rate, log-uniform -> generations log-uniform on [500, 2000]
    r = row()
    mr.date_splits([r], mu=1e-8, mu_range=(0.5e-8, 2e-8), g=1.0, sampling_year=2000, threshold_year=1492, n_draws=200000)
    q = lambda p: 500 * 4 ** p   # noqa: E731  quantile of log-uniform [500, 2000]
    assert r["years_low"] == pytest.approx(q(0.025), rel=0.01)
    assert r["years_high"] == pytest.approx(q(0.975), rel=0.01)
    assert r["years_median"] == pytest.approx(1000, rel=0.01)
    # after 1492 <=> years <= 508:  P = log(508/500)/log(4)
    assert r["p_after_threshold"] == pytest.approx(math.log(508 / 500) / math.log(4), abs=0.005)
    assert r["vs_threshold"] == "before"


def test_ci_is_the_central_95_percent_with_fixed_rates():
    r = row(t=100, lo=50, hi=200)
    mr.date_splits([r], mu=1e-8, g=1.0, sampling_year=2000, threshold_year=1492, n_draws=200000)
    assert r["years_low"] == pytest.approx(50, rel=0.02) and r["years_high"] == pytest.approx(200, rel=0.02)
    assert r["vs_threshold"] == "after"


def test_uncertain_and_issues_reported():
    r = row(t=500, lo=300, hi=800, issues="best model not at a likelihood optimum")
    notes = mr.date_splits([r], mu=1e-8, g=1.0, sampling_year=2000, threshold_year=1492)
    assert r["vs_threshold"] == "uncertain"
    line = next(n for n in notes if "dated" in n)
    assert "P(after 1492)" in line and "not at a likelihood optimum" in line
    assert "only if the fit were reliable" in line
    assert mr.classify_verdict(line) == ("answer", True)          # shown with a warning marker


def test_years_from_gadma_converted_back_to_generations():
    r = row(t=2000.0, units="years (absolute)")
    mr.date_splits([r], mu=1e-8, g=2.0, sampling_year=2000, threshold_year=1492)
    assert r["generations_low"] == pytest.approx(1000)


def test_relative_units_not_dated_and_range_warning():
    rel = row(mode="relative")
    notes = mr.date_splits([rel, row()], mu=1e-8, g=1.0, sampling_year=2000, threshold_year=1492)
    assert "years_low" not in rel and any("--mutation_rate_range" in n for n in notes)


def test_fit_issues():
    conv_bad = {"convergence": {"converged": False}}
    assert "best model not at a likelihood optimum" in mr.fit_issues({}, conv_bad, {"x": 1}, 10.0)
    refit_ok = {"convergence": {"converged": False}, "refit": {"method": "Godambe at the re-optimised optimum"}}
    assert mr.fit_issues({}, refit_ok, {"x": 1}, 10.0) == []
    capped = {"refit": {"method": "bootstrap refits of ...", "n_refits": 20, "refits_converged": 5}}
    assert any("too narrow" in i for i in mr.fit_issues({}, capped, {"x": 1}, 10.0))
    assert "no confidence interval" in mr.fit_issues({}, {}, None, math.nan)
    rep = {"repeat_convergence": {"n_repeats": 4, "n_at_best": 1}}
    assert any("not reproduced" in i for i in mr.fit_issues(rep, {}, {"x": 1}, 10.0))


def test_parse_range():
    assert mr.parse_range("2e-8,0.5e-8") == (0.5e-8, 2e-8)
    assert mr.parse_range(None) is None


def test_no_threshold_year_no_comparison():
    # 1.22.0: the threshold year is optional; without it no P(after) is computed or printed
    r = row(t=500, lo=300, hi=800)
    notes = mr.date_splits([r], mu=1e-8, g=1.0, sampling_year=2000)
    assert r["years_low"] > 0 and "p_after_threshold" not in r and "vs_threshold" not in r
    line = next(n for n in notes if "dated" in n)
    assert "P(after" not in line and "1492" not in line
