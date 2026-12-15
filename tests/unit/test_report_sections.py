"""Verdict grouping (make_report.classify_verdict) on lines taken from real test reports."""
import pytest

import make_report as mr

CASES = [
    ("ψ/TDOA over P0, P1, P2 places the origin of spread at 30.00, 123.00 (nearest: P2).", "answer", False),
    ("Diversity declines with distance from 30.00, 123.00 (r = -0.22); only weak support for a serial-founder "
     "expansion.", "answer", False),
    ("P0-P1-P2: best fit is topology (P0,(P1,P2)) under model st111 ... Only 1 of 2 GADMA repeats reached the best "
     "likelihood: the optimum is not reproduced — increase --gadma_repeats.", "answer", True),
    ("P0-P1-P2: of the modelled populations, the one closest to the geographic origin is P2 — not GADMA's "
     "first-diverging lineage. This is not a contradiction.", "answer", False),
    ("S: split P0–P2 dated 200–4,800 years before sampling (2,800 BCE to 1,800 CE; ...) — spans 1492: the data "
     "cannot decide between a post-1492 introduction and an older split.", "answer", True),
    ("Divergence P0–P2 fitted in sets P0-P1-P2,P0-P2-P4: INCONSISTENT (CIs do not overlap).", "answer", True),
    ("WARNING: the diversity-cline optimum lies on the edge of the search grid.", "caveat", False),
    ("P0-P1-P2: the best model fits the SFS poorly (11% of cells have |residual| > 3).", "caveat", False),
    ("1 sample(s) have too many lopsided heterozygotes for one diploid individual.", "caveat", False),
    ("Too few bootstrap spectra for the number of model parameters in 3 fit(s).", "caveat", False),
    ("1 of 2 specimen(s) collected before 1950 were removed by the sample QC: P1_3 (1921, missing 0.51 > 0.5).",
     "caveat", False),
    ("Clonality / inbreeding: no population shows strong multilocus LD between unlinked loci.", "note", False),
    ("QC: 11 of 12 samples and 1871 sites passed site/sample filters; 1 QC warning(s) — see Data QC.", "note", False),
    ("Absolute units: genome-wide callable length 91,153 bp (from the GVCFs).", "note", False),
]


@pytest.mark.parametrize("text,kind,flag", CASES)
def test_classify(text, kind, flag):
    assert mr.classify_verdict(text) == (kind, flag)


def test_html_sections_order_and_notes_collapsed():
    out = mr.verdict_html([c[0] for c in CASES])
    a, c, n = out.find("Answers"), out.find("Caveats that change interpretation"), out.find("Data notes")
    assert 0 <= a < c < n and "<details" in out[n - 60:] and "⚠" in out


def test_continuation_lines_follow_their_parent():
    vs = ["Old-specimen sensitivity (collected before 1950; 2 specimens): 1 statistic(s) change when old specimens "
          "are excluded — see flags.", "  · P1: Tajima's D changes by -0.12 without old specimens.",
          "QC: 12 of 12 samples passed."]
    assert [k for k, _ in mr.classify_all(vs)] == ["caveat", "caveat", "note"]
