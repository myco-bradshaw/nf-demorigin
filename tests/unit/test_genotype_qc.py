"""Mixture / reference-bias statistics (bin/genotype_qc.py) on synthetic genotypes with known answers."""
import json
import math
import random

import pytest

from conftest import run_script
from genotype_qc import p_skew, spearman


def brute_p_skew(n, frac):
    t = math.ceil(frac * n) - 1
    return sum(math.comb(n, k) for k in range(n + 1) if min(k, n - k) <= t) / 2 ** n


@pytest.mark.parametrize("n", [10, 11, 15, 20, 37])
def test_p_skew_matches_brute_force(n):
    assert p_skew(n, 0.3) == pytest.approx(brute_p_skew(n, 0.3))


def test_spearman_signs_and_p():
    rng = random.Random(1)
    x = list(range(20))
    up = spearman(x, [v * 2 + 1 for v in x], 199, rng)
    down = spearman(x, [-v for v in x], 199, rng)
    assert up["rho"] == pytest.approx(1.0) and up["p"] <= 0.01
    assert down["rho"] == pytest.approx(-1.0)
    assert spearman([1, 2, 3], [3, 2, 1], 99, rng) is None   # too few points


def write_vcf(path, n_sites=3000, mixed=("S7",), seed=3):
    """10 diploid samples in 2 populations; hets read Binomial(20, 0.5) except the mixed sample, which gets
    extra lopsided 'hets' (a second individual's alleles at ~20% of reads)."""
    rng = random.Random(seed)
    samples = [f"S{i}" for i in range(10)]
    lines = ["##fileformat=VCFv4.2", '##FORMAT=<ID=GT,Number=1,Type=String,Description="g">',
             '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="a">', "##contig=<ID=c1,length=1000000>",
             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples)]
    for i in range(n_sites):
        cols = []
        for s in samples:
            u = rng.random()
            if u < 0.1:
                a = sum(rng.random() < 0.5 for _ in range(20))
                cols.append(f"0/1:{20 - a},{a}")
            elif s in mixed and u < 0.25:
                a = sum(rng.random() < 0.2 for _ in range(20))
                cols.append(f"0/1:{20 - a},{a}" if a >= 2 else "0/0:20,0")
            else:
                cols.append("0/0:20,0")
        lines.append(f"c1\t{100 + i * 300}\t.\tA\tG\t50\tPASS\t.\tGT:AD\t" + "\t".join(cols))
    path.write_text("\n".join(lines) + "\n")
    pm = path.parent / "pm.txt"
    pm.write_text("".join(f"{s}\t{'P1' if int(s[1:]) < 5 else 'P2'}\n" for s in samples))
    return pm


def test_mixed_sample_flagged_alone(tmp):
    pm = write_vcf(tmp / "g.vcf")
    run_script("genotype_qc.py", "--vcf", tmp / "g.vcf", "--popmap", pm, "--permutations", 99, "--out", tmp / "q")
    s = json.loads((tmp / "q_summary.json").read_text())
    assert s["mixed_samples"] == ["S7"]
    assert not s["reference_bias_signal"]


def test_no_flags_on_clean_data(tmp):
    pm = write_vcf(tmp / "g.vcf", mixed=())
    run_script("genotype_qc.py", "--vcf", tmp / "g.vcf", "--popmap", pm, "--permutations", 99, "--out", tmp / "q")
    assert json.loads((tmp / "q_summary.json").read_text())["mixed_samples"] == []


def test_haploid_skips_allele_balance(tmp):
    pm = write_vcf(tmp / "g.vcf")
    run_script("genotype_qc.py", "--vcf", tmp / "g.vcf", "--popmap", pm, "--ploidy", "haploid",
               "--permutations", 99, "--out", tmp / "q")
    s = json.loads((tmp / "q_summary.json").read_text())
    assert s["allele_balance_tested"] is False and s["mixed_samples"] == []


def test_mixture_verdict_reused_not_recomputed(tmp):
    pm = write_vcf(tmp / "g.vcf")
    (tmp / "earlier.json").write_text(json.dumps({"mixed_samples": ["S2"]}))
    run_script("genotype_qc.py", "--vcf", tmp / "g.vcf", "--popmap", pm, "--mixture-verdict", tmp / "earlier.json",
               "--permutations", 19, "--out", tmp / "q")
    assert json.loads((tmp / "q_summary.json").read_text())["mixed_samples"] == ["S2"]   # S7 not re-flagged


def test_pi_per_bp_uses_population_call_rate(tmp):
    # P1 = a,b ; P2 = c,d. Site 1: P1 both called (het + hom) ; site 2: P1 only one sample called
    lines = ["##fileformat=VCFv4.2", '##FORMAT=<ID=GT,Number=1,Type=String,Description="g">', "##contig=<ID=c1,length=1000>",
             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\tc\td",
             "c1\t10\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/0\t0/0\t0/0",
             "c1\t20\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t./.\t0/0\t0/0"]
    (tmp / "v.vcf").write_text("\n".join(lines) + "\n")
    (tmp / "pm.txt").write_text("a\tP1\nb\tP1\nc\tP2\nd\tP2\n")
    (tmp / "cs.json").write_text(json.dumps({"by_sample": {}, "by_population": {"P1": {"callable_bp": 100},
                                                                                "P2": {"callable_bp": 100}}}))
    for rate, want in ((0.5, 0.5 + 1.0), (1.0, 0.5)):   # pi at site 1 = 2*1*3/(4*3) = 0.5; site 2 (n=2 alleles) = 1
        run_script("genotype_qc.py", "--vcf", tmp / "v.vcf", "--popmap", tmp / "pm.txt", "--callable", tmp / "cs.json",
                   "--pop-call-rate", rate, "--permutations", 19, "--out", tmp / "q")
        pb = json.loads((tmp / "q_summary.json").read_text())["diversity_per_bp"]
        assert pb["P1"] == pytest.approx(want / 100)


def test_transition_excess_detects_old_specimen_reference_pull():
    from genotype_qc import transition_excess
    rows = [{"sample": "m", "population": "P", "year": 2010}, {"sample": "o", "population": "P", "year": 1920}]

    def acc(vals):
        return [len(vals), sum(vals), sum(v * v for v in vals)]
    rng = random.Random(2)
    noise = lambda m: [m + rng.uniform(-0.1, 0.1) for _ in range(400)]   # noqa: E731
    st = {"m": {"ts": acc(noise(0.51)), "tv": acc(noise(0.51))}, "o": {"ts": acc(noise(0.56)), "tv": acc(noise(0.51))}}
    r = transition_excess(rows, st, 1950, None)
    assert r["signal"] and r["excess"] == pytest.approx(0.05, abs=0.01)
    st["o"]["ts"] = acc(noise(0.51))
    assert not transition_excess(rows, st, 1950, None)["signal"]
