process PSI_ORIGIN {
    tag "$meta.id"
    label 'process_medium'
    label 'demorigin_python'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(vcf)
    path popmap
    path coords
    path sample_coords   // [] if not provided

    output:
    tuple val(meta), path("psi_*"), emit: results
    path "versions.yml"           , emit: versions

    script:
    def outgroup = params.outgroup_pop ? "--outgroup ${params.outgroup_pop}" : ''
    def opops    = params.origin_pops ? "--origin-pops '${params.origin_pops}'" : ''
    def scoords  = sample_coords ? "--sample-coords ${sample_coords}" : ''
    """
    demorigin_tools.py psi \\
        --vcf ${vcf} --popmap ${popmap} --coords ${coords} \\
        --ancestral ${params.ancestral} ${outgroup} --ploidy ${params.ploidy} \\
        --n ${params.psi_downsample} \\
        --block-bp ${params.psi_block_bp} \\
        --bootstrap ${params.psi_bootstrap} \\
        --grid-step ${params.grid_step} --grid-margin ${params.grid_margin} --grid-margin-max ${params.grid_margin_max} \\
        --seed ${params.seed} \\
        ${opops} ${scoords} \\
        --out psi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        demorigin_tools: \$(demorigin_tools.py --version)
    \$(py_versions.py python numpy)
    END_VERSIONS
    """

    stub:
    """
    touch psi_summary.json psi_grid.tsv psi_pairs.tsv psi_bootstrap.tsv
    echo '"${task.process}": {demorigin_tools: stub}' > versions.yml
    """
}
