process MIXTURE_QC {
    tag "$meta.id"
    label 'process_low'
    label 'demorigin_python'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(vcf), path(keep)   // site-filtered VCF, samples kept by VCF_SAMPLE_QC
    path popmap                              // QC-cleaned popmap
    path sample_callable                     // per-sample callable bp (--input route) or []
    path years                               // sample,year table or []

    output:
    tuple val(meta), path("keep_final.txt"), emit: keep
    path "popmap.final.txt"                , emit: popmap
    path "mixture_qc_summary.json"         , emit: json
    path "mixture_qc_samples.tsv"          , emit: tsv
    path "versions.yml"                    , emit: versions

    script:
    // Mixed/contaminated samples (allele balance, bin/genotype_qc.py) checked before the final filter, so
    // that with --exclude_mixed they are left out of every analysis of this run (SFS, psi, cline, GADMA).
    // Without it they are only reported (GENOTYPE_QC repeats the check on the analysed samples).
    def og = params.outgroup_pop ? "--outgroup ${params.outgroup_pop}" : ''
    """
    genotype_qc.py --vcf ${vcf} --popmap ${popmap} ${og} --ploidy ${params.ploidy} \\
        ${sample_callable ? "--callable ${sample_callable}" : ''} \\
        ${years ? "--years ${years} --old-year ${params.old_sample_year}" : ''} \\
        --ab-min-depth ${params.ab_min_depth} --ab-max-excess ${params.ab_max_excess} \\
        --permutations 99 --seed ${params.seed} --out mixture_qc
    rm -f mixture_qc_populations.tsv mixture_qc.png

    python - <<'PY'
import json
s = json.load(open("mixture_qc_summary.json"))
drop = set(s.get("mixed_samples", [])) if ${params.exclude_mixed ? 'True' : 'False'} else set()
s["excluded"] = sorted(drop)
s["exclude_mixed"] = ${params.exclude_mixed ? 'True' : 'False'}
json.dump(s, open("mixture_qc_summary.json", "w"), indent=1)
with open("${keep}") as fh, open("keep_final.txt", "w") as out:
    for line in fh:
        if line.strip() and line.split()[0] not in drop:
            out.write(line)
with open("${popmap}") as fh, open("popmap.final.txt", "w") as out:
    for line in fh:
        f = line.split()
        if not f or f[0] not in drop:
            out.write(line)
print(f"mixed: {sorted(s.get('mixed_samples', []))}; excluded: {sorted(drop)}")
PY

    printf '"%s":\\n    genotype_qc: %s\\n' '${task.process}' "\$(genotype_qc.py --version)" > versions.yml
    """

    stub:
    """
    cp ${keep} keep_final.txt
    cp ${popmap} popmap.final.txt
    echo '{"mixed_samples": [], "excluded": []}' > mixture_qc_summary.json
    printf 'sample\\n' > mixture_qc_samples.tsv
    echo '"${task.process}": {genotype_qc: stub}' > versions.yml
    """
}
