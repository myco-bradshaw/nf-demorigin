process CALLABLE_SITES {
    label 'process_medium'
    label 'demorigin_calling'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(samples), path(gvcfs, stageAs: 'gvcf/*'), path(tbis, stageAs: 'gvcf/*')
    path popmap                                         // QC-cleaned popmap: the samples the analyses use
    path site_summary                                   // VCF_SITE_FILTER summary (its depth cap) or []
    path raw_vcf, stageAs: 'raw_joint/*'                // raw joint VCF (indel windows of --snp_gap) or []
    tuple path(fasta), path(fai), path(dict), path(index)

    output:
    path "${prefix}.json", emit: json
    path "${prefix}.tsv" , emit: tsv
    path "versions.yml"       , emit: versions

    script:
    prefix = task.ext.prefix ?: 'callable_sites'
    def args = task.ext.args ?: ''
    def gl = gvcfs instanceof List ? gvcfs : [gvcfs]
    def og = params.outgroup_pop ? "--outgroup ${params.outgroup_pop}" : ''
    def mm = params.max_missing != null ? "--max-missing ${params.max_missing}" : ''
    // --skip_qc: the SNPs get no genotype masking or depth cap, so neither do the callable sites
    def min_dp = params.skip_qc ? 1 : params.min_gt_depth
    def min_gq = params.skip_qc ? 0 : params.min_gq
    def depth_factor = params.skip_qc ? 1000000 : params.max_depth_factor
    """
    callable_sites.py --gvcfs ${gl.join(' ')} --samples ${samples.join(' ')} \\
        --popmap ${popmap} ${og} --fai ${fai} \\
        --min-dp ${min_dp} --min-gq ${min_gq} \\
        --pop-call-rate ${params.min_pop_call_rate ?: 0} ${mm} --max-depth-factor ${depth_factor} \\
        ${site_summary ? "--site-filter-summary ${site_summary}" : ''} \\
        ${raw_vcf ? "--vcf ${raw_vcf} --snp-gap ${params.snp_gap}" : ''} \\
        ${args} --out ${prefix}

    printf '"%s":\\n    callable_sites: %s\\n    bcftools: %s\\n' '${task.process}' "\$(callable_sites.py --version)" \\
        "\$(bcftools --version | head -n1 | sed 's/bcftools //')" > versions.yml
    """

    stub:
    prefix = task.ext.prefix ?: 'callable_sites'
    """
    echo '{"genome_length": 120000, "joint_callable_bp": 100000, "by_population": {}, "by_sample": {}}' > ${prefix}.json
    printf 'level\\tname\\tn_samples\\tcallable_bp\\tfraction_of_genome\\n' > ${prefix}.tsv
    echo '"${task.process}": {callable_sites: stub}' > versions.yml
    """
}
