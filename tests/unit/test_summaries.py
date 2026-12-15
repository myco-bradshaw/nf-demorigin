"""SFS bookkeeping (thinning share), mapping-QC flags and report helpers."""
import json

from conftest import run_script


def test_sfs_reads_snp_subsample_header(tmp):
    samples = [f"A{i}" for i in range(3)] + [f"B{i}" for i in range(3)]
    lines = ["##fileformat=VCFv4.2", "##demorigin_snp_subsample=0.125",
             '##FORMAT=<ID=GT,Number=1,Type=String,Description="g">',
             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples)]
    for i in range(40):
        gts = ["0/1" if (i + j) % 3 == 0 else "0/0" for j in range(6)]
        lines.append(f"c1\t{1000 * (i + 1)}\t.\tA\tC\t50\tPASS\t.\tGT\t" + "\t".join(gts))
    (tmp / "v.vcf").write_text("\n".join(lines) + "\n")
    (tmp / "pm.txt").write_text("".join(f"{s}\t{s[0]}\n" for s in samples))
    run_script("demorigin_tools.py", "sfs", "--vcf", tmp / "v.vcf", "--popmap", tmp / "pm.txt", "--pops", "A,B",
               "--ancestral", "ref", "--ploidy", "diploid", "--projections", "4,4", "--bootstrap", 0,
               "--block-bp", 5000, "--seed", 1, "--out", tmp / "s")
    d = json.loads((tmp / "s.json").read_text())
    assert d["snp_subsample"] == 0.125
    assert d["site_fraction_parts"]["snp_subsample"] == 0.125
    assert 0 < d["site_fraction"] <= 1        # the share is kept apart, not folded into site_fraction


def test_mapping_flags(tmp):
    base = {"population": "P", "mapping_rate": 0.98, "duplicate_rate": 0.1, "mean_depth": 12,
            "ct1": 0.003, "ct_interior": 0.002, "ct_5prime": [0.003] * 25, "ga_3prime": None, "mask_bp": 0}
    recs = {
        "ok": dict(base, sample="ok"),
        "lowmap": dict(base, sample="lowmap", mapping_rate=0.3),
        "shallow": dict(base, sample="shallow", mean_depth=2),
        "oldclean": dict(base, sample="oldclean", historical=True),
        "newdamaged": dict(base, sample="newdamaged", ct1=0.2),
    }
    paths = []
    for k, v in recs.items():
        p = tmp / f"{k}.bam_qc.json"
        p.write_text(json.dumps(v))
        paths.append(p)
    run_script("mapping_summary.py", *paths, "--damage-mask-bp", "auto", "--outdir", tmp)
    f = json.loads((tmp / "mapping_summary.json").read_text())["flagged"]
    assert f == {"low_mapping": ["lowmap"], "low_depth": ["shallow"],
                 "weak_damage_for_historical": ["oldclean"], "damage_in_modern_sample": ["newdamaged"]}


def test_report_point_estimate_prefers_reoptimised():
    import make_report as mr
    assert mr._point({"value": 10.0, "value_reoptimised": 12.0}) == 12.0
    assert mr._point({"value": 10.0, "value_reoptimised": float("nan")}) == 10.0
    assert mr._point({"value": 10.0, "value_reoptimised": ""}) == 10.0


def test_report_reference_bias_meets_origin():
    import make_report as mr
    gq = {"summary": {"warnings": [], "reference_bias_signal": True, "closest_population_to_reference": "Asia",
                      "diversity_per_bp": {}}}
    notes = mr.genotype_qc_notes(gq, [], {"ψ/TDOA": "Asia", "diversity cline": "Africa"})
    assert any("may be partly" in n and "Asia" in n for n in notes)
    gq["summary"]["reference_bias_signal"] = False
    assert not mr.genotype_qc_notes(gq, [], {"ψ/TDOA": "Asia"})


def _div_inputs(tmp):
    samples = [f"{p}{i}" for p in "ABC" for i in range(3)]
    lines = ["##fileformat=VCFv4.2", '##FORMAT=<ID=GT,Number=1,Type=String,Description="g">',
             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples)]
    for i in range(60):
        gts = ["0/1" if (i + j) % 4 == 0 else "0/0" for j in range(9)]
        lines.append(f"c1\t{100 * (i + 1)}\t.\tA\tC\t50\tPASS\t.\tGT\t" + "\t".join(gts))
    (tmp / "v.vcf").write_text("\n".join(lines) + "\n")
    (tmp / "pm.txt").write_text("".join(f"{s}\t{s[0]}\n" for s in samples))
    (tmp / "c.csv").write_text("population,latitude,longitude\nA,0,0\nB,0,10\nC,0,20\n")


def test_cline_uses_pi_per_bp_when_complete(tmp):
    _div_inputs(tmp)
    (tmp / "bp.tsv").write_text("population\tpi_per_callable_bp\nA\t0.004\nB\t0.003\nC\t0.002\n")
    run_script("demorigin_tools.py", "diversity", "--vcf", tmp / "v.vcf", "--popmap", tmp / "pm.txt",
               "--coords", tmp / "c.csv", "--grid-step", 2, "--per-bp", tmp / "bp.tsv", "--out", tmp / "d")
    s = json.loads((tmp / "d_summary.json").read_text())
    assert s["cline_statistic"] == "pi_per_callable_bp"
    assert s["origin"]["r"] < -0.9          # diversity falls steadily from A to C


def test_cline_falls_back_when_a_population_lacks_pi(tmp):
    _div_inputs(tmp)
    (tmp / "bp.tsv").write_text("population\tpi_per_callable_bp\nA\t0.004\nB\t\nC\t0.002\n")
    run_script("demorigin_tools.py", "diversity", "--vcf", tmp / "v.vcf", "--popmap", tmp / "pm.txt",
               "--coords", tmp / "c.csv", "--grid-step", 2, "--per-bp", tmp / "bp.tsv", "--out", tmp / "d")
    assert json.loads((tmp / "d_summary.json").read_text())["cline_statistic"] == "He_snp_mean"
