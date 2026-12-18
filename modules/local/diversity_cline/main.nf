process DIVERSITY_CLINE {
    tag "$meta.id"
    label 'process_single'
    label 'demorigin_python'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(vcf)
    path popmap
    path coords
    path per_bp     // genotype_qc_populations.tsv (pi per callable bp, --input route) or []
    path pop_region, stageAs: 'pop_region.tsv'   // refined population -> original region (--population_refinement) or []

    output:
    tuple val(meta), path("diversity_*"), emit: results
    path "versions.yml"                 , emit: versions

    script:
    def outgroup = params.outgroup_pop ? "--outgroup ${params.outgroup_pop}" : ''
    def opops    = params.origin_pops ? "--origin-pops '${params.origin_pops}'" : ''
    """
    demorigin_tools.py diversity \\
        --vcf ${vcf} --popmap ${popmap} --coords ${coords} ${outgroup} --ploidy ${params.ploidy} \\
        --grid-step ${params.grid_step} --grid-margin ${params.grid_margin} --grid-margin-max ${params.grid_margin_max} \\
        ${opops} ${per_bp ? "--per-bp ${per_bp}" : ''} ${pop_region ? '--pop-region pop_region.tsv' : ''} \\
        --block-bp ${params.psi_block_bp} --bootstrap ${params.psi_bootstrap} --seed ${params.seed} \\
        --out diversity

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        demorigin_tools: \$(demorigin_tools.py --version)
    \$(py_versions.py python numpy)
    END_VERSIONS
    """

    stub:
    """
    touch diversity_summary.json diversity_grid.tsv diversity_by_pop.tsv
    echo '"${task.process}": {demorigin_tools: stub}' > versions.yml
    """
}
