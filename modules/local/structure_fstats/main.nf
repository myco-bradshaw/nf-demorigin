process STRUCTURE_FSTATS {
    tag "$meta.id"
    label 'process_low'
    label 'demorigin_python'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(vcf)
    path popmap

    output:
    tuple val(meta), path("fstats_*.tsv"), path("fstats_fstats_summary.json"), emit: fstats
    tuple val(meta), path("fstats_treemix.frq.gz")                            , emit: treemix_input
    path "versions.yml"                                                       , emit: versions

    script:
    def outgroup = params.outgroup_pop ? "--outgroup ${params.outgroup_pop}" : ''
    """
    structure_stats.py \\
        --vcf ${vcf} --popmap ${popmap} \\
        --ancestral ${params.ancestral} ${outgroup} --ploidy ${params.ploidy} \\
        --block-bp ${params.bootstrap_block_bp} \\
        --out fstats

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        structure_stats: \$(structure_stats.py --version)
    \$(py_versions.py python numpy)
    END_VERSIONS
    """

    stub:
    """
    touch fstats_f3_admixture.tsv fstats_f4.tsv
    echo '{}' > fstats_fstats_summary.json
    echo "A B" | gzip > fstats_treemix.frq.gz
    echo '"${task.process}": {structure_stats: stub}' > versions.yml
    """
}
