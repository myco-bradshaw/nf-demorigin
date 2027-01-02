process VCF_SAMPLE_QC {
    tag "$meta.id"
    label 'process_low'
    label 'demorigin_python'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(vcf), path(csi)
    path stats
    path popmap
    path sample_years   // [] if not provided
    path mixture        // mixture_qc_summary.json (MIXTURE_QC) or []: samples flagged as mixed or contaminated

    output:
    tuple val(meta), path("qc/keep_samples.txt"), emit: keep
    path "qc/popmap.qc.txt"                     , emit: popmap
    path "qc/qc_summary.json"                   , emit: summary
    path "qc/*"                                 , emit: all
    path "versions.yml"                         , emit: versions

    script:
    def outgroup = params.outgroup_pop ? "--outgroup ${params.outgroup_pop}" : ''
    def clone    = params.clone_correct ? "--clone-correct --clone-threshold ${params.clone_threshold}" : ''
    """
    export MPLBACKEND=Agg
    vcf_sample_qc.py \\
        --vcf ${vcf} --popmap ${popmap} --stats ${stats} \\
        --outdir qc ${outgroup} \\
        --ploidy ${params.ploidy} \\
        --max-sample-missing ${params.max_sample_missing} \\
        ${clone} --relatedness-threshold ${params.relatedness_threshold} ${params.remove_relatives ? '--remove-relatives' : ''} \\
        ${mixture ? "--mixture ${mixture}" : ''} ${mixture && params.exclude_mixed ? '--exclude-mixed' : ''} \\
        --max-sites ${params.qc_max_sites} \\
        --min-samples-per-pop ${params.min_samples_per_pop} \\
        --seed ${params.seed} \\
        ${sample_years ? "--sample-years ${sample_years} --old-year ${params.old_sample_year}" : ''} ${sample_years && params.max_sample_missing_old != null ? "--max-sample-missing-old ${params.max_sample_missing_old}" : ''} ${sample_years && params.exclude_before ? "--exclude-before ${params.exclude_before}" : ''}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        vcf_sample_qc: \$(vcf_sample_qc.py --version)
    \$(py_versions.py python numpy matplotlib)
END_VERSIONS
    """

    stub:
    """
    mkdir -p qc
    bcftools query -l ${vcf} > qc/keep_samples.txt 2>/dev/null || touch qc/keep_samples.txt
    cp ${popmap} qc/popmap.qc.txt
    echo '{}' > qc/qc_summary.json
    echo '"${task.process}": {vcf_sample_qc: stub}' > versions.yml
    """
}
