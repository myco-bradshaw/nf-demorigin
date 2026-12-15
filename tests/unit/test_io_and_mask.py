"""Shared readers (bin/demorigin_io.py) and the damage-mask decision (bin/bam_qc.py)."""
import gzip
import math

import pytest

import demorigin_io as dio
from bam_qc import choose_mask


# ---------------------------------------------------------------- demorigin_io
def test_read_popmap_skips_comments_and_blank(tmp):
    p = tmp / "pm.txt"
    p.write_text("# header\nA\tP1\n\nB  P2 extra\n")
    assert dio.read_popmap(p) == {"A": "P1", "B": "P2"}


def test_read_popmap_rejects_one_field_line(tmp):
    p = tmp / "pm.txt"
    p.write_text("A P1\nBROKEN\n")
    with pytest.raises(SystemExit):
        dio.read_popmap(p)


@pytest.mark.parametrize("text", [
    "sample,year\nA,1921\nB,N/A\n",                 # csv
    "sample\tyear\nA\t1921\nB\tNA\n",               # tsv, any extension
    "Sample_Name\tYear\nA\t1921\nB\t\n",            # loose column names
    "sample,year_collected\nA,1921.0\nB,unknown\n",
])
def test_read_years_formats(tmp, text):
    p = tmp / "years.txt"
    p.write_text(text)
    assert dio.read_years(p) == {"A": 1921, "B": None}


def test_read_years_missing_columns_is_an_error(tmp):
    p = tmp / "y.csv"
    p.write_text("id,when\nA,1921\n")
    with pytest.raises(SystemExit):
        dio.read_years(p)


def test_read_years_empty_path():
    assert dio.read_years(None) == {}


def test_median():
    assert dio.median([]) is None
    assert dio.median([3, 1, 2]) == 2
    assert dio.median([4, 1, 3, 2]) == 2.5


def test_open_any_gz(tmp):
    p = tmp / "x.txt.gz"
    with gzip.open(p, "wt") as fh:
        fh.write("hello\n")
    with dio.open_any(p) as fh:
        assert fh.read() == "hello\n"


# ---------------------------------------------------------------- damage mask
def profile(peak, decay=2.0, base=0.002, n=25):
    return [base + peak * math.exp(-i / decay) for i in range(n)]


def res(ct, ga=None, c1=5000, g1=5000, base=0.002):
    return {"ct_5prime": ct, "ga_3prime": ga, "ct_interior": base, "c_at_5prime_1": c1, "g_at_3prime_1": g1}


def test_auto_mask_follows_damage_tail():
    # excess 0.3*exp(-i/2) >= 0.01 up to i = 6  -> 7 bases
    n, why, n5, n3 = choose_mask(res(profile(0.3), profile(0.3)), "auto", 0.01, 10, True)
    assert (n, n5, n3) == (7, 7, 7) and why == "measured damage tail"


def test_auto_mask_zero_for_undamaged_even_if_historical():
    n, *_ = choose_mask(res(profile(0.0), profile(0.0)), "auto", 0.01, 10, True)
    assert n == 0


def test_auto_mask_applies_to_unlabelled_damaged_sample():
    n, *_ = choose_mask(res(profile(0.1)), "auto", 0.01, 10, False)
    assert n > 0


def test_auto_mask_is_capped():
    n, *_ = choose_mask(res(profile(0.9, decay=20)), "auto", 0.01, 10, True)
    assert n == 10


def test_auto_mask_without_enough_reads_falls_back():
    assert choose_mask(res(profile(0.3), c1=10, g1=10), "auto", 0.01, 10, True)[0] == 3
    assert choose_mask(res(profile(0.3), c1=10, g1=10), "auto", 0.01, 10, False)[0] == 0


@pytest.mark.parametrize("mode,hist,expect", [("3", True, 3), (3, True, 3), ("3", False, 0), ("0", True, 0)])
def test_fixed_mask(mode, hist, expect):
    assert choose_mask(res(profile(0.3)), mode, 0.01, 10, hist)[0] == expect
