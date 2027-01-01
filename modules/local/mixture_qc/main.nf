process MIXTURE_QC {
    tag "$meta.id"
    label 'process_low'
    label 'demorigin_python'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(vcf)   // site-filtered VCF, all samples
    path popmap
    path sample_callable         // per-sample callable bp (--input route) or []
    path years                   // sample,year table or []

    output:
    path "mixture_qc_summary.json", emit: json
    path "mixture_qc_samples.tsv" , emit: tsv
    path "versions.yml"           , emit: versions

    script:
    // Mixed/contaminated samples (allele balance, bin/genotype_qc.py), before VCF_SAMPLE_QC looks for clones and relatives:
    // DNA of two individuals looks related to both. With --exclude_mixed VCF_SAMPLE_QC removes them first; without it they are
    // only reported (GENOTYPE_QC reuses these flags). Samples the missingness filter will remove are not part of the cohort.
    def og  = params.outgroup_pop ? "--outgroup ${params.outgroup_pop}" : ''
    def old = years && params.max_sample_missing_old != null ? "--max-sample-missing-old ${params.max_sample_missing_old}" : ''
    """
    genotype_qc.py --vcf ${vcf} --popmap ${popmap} ${og} --ploidy ${params.ploidy} \\
        ${sample_callable ? "--callable ${sample_callable}" : ''} \\
        ${years ? "--years ${years} --old-year ${params.old_sample_year}" : ''} \\
        --max-sample-missing ${params.max_sample_missing} ${old} \\
        --ab-min-depth ${params.ab_min_depth} --ab-max-excess ${params.ab_max_excess} \\
        --permutations 99 --seed ${params.seed} --out mixture_qc
    rm -f mixture_qc_populations.tsv mixture_qc.png

    python - <<'PY'
import json
s = json.load(open("mixture_qc_summary.json"))
s["exclude_mixed"] = ${params.exclude_mixed ? 'True' : 'False'}
s["excluded"] = sorted(s.get("mixed_samples", [])) if s["exclude_mixed"] else []
json.dump(s, open("mixture_qc_summary.json", "w"), indent=1)
print(f"mixed: {sorted(s.get('mixed_samples', []))}; excluded: {s['excluded']}")
PY

    printf '"%s":\\n    genotype_qc: %s\\n' '${task.process}' "\$(genotype_qc.py --version)" > versions.yml
    """

    stub:
    """
    echo '{"mixed_samples": [], "excluded": []}' > mixture_qc_summary.json
    printf 'sample\\n' > mixture_qc_samples.tsv
    echo '"${task.process}": {genotype_qc: stub}' > versions.yml
    """
}
