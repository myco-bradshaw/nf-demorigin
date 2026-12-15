process OLD_SAMPLE_SENSITIVITY {
    tag "$meta.id"
    label 'process_medium'
    label 'demorigin_python'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(vcf)
    path damage_vcf, stageAs: 'damage/*'   // site-QC'd VCF before transversion filter / thinning
    path popmap
    path sample_years
    path sample_coords, stageAs: 'specimen_coords/*'   // [] if not provided

    output:
    tuple val(meta), path("sensitivity_*"), emit: results
    path "versions.yml"                   , emit: versions

    script:
    def outgroup = params.outgroup_pop ? "--outgroup ${params.outgroup_pop}" : ''
    """
    old_sample_sensitivity.py \\
        --vcf ${vcf} --damage-vcf ${damage_vcf} --popmap ${popmap} --years ${sample_years} \\
        --threshold-year ${params.old_sample_year} ${params.transversions_only ? '--transversions-only' : ''} \\
        --ancestral ${params.ancestral} ${outgroup} --ploidy ${params.ploidy} \\
        --psi-n ${params.psi_downsample} \\
        --bootstrap ${params.psi_bootstrap} --seed ${params.seed} \\
        --block-bp ${params.bootstrap_block_bp} \\
        ${sample_coords ? "--sample-coords ${sample_coords}" : ''} \\
        ${params.origin_pops ? "--origin-pops '${params.origin_pops}'" : ''} \\
        --grid-step ${params.grid_step} --grid-margin ${params.grid_margin} \\
        --out sensitivity

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        old_sample_sensitivity: \$(old_sample_sensitivity.py --version)
    \$(py_versions.py python numpy)
    END_VERSIONS
    """

    stub:
    """
    touch sensitivity_populations.tsv sensitivity_psi.tsv sensitivity_samples.tsv sensitivity_specimens.tsv
    echo '{}' > sensitivity_summary.json
    echo '"${task.process}": {old_sample_sensitivity: stub}' > versions.yml
    """
}
