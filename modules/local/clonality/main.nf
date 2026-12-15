process CLONALITY {
    tag "$meta.id"
    label 'process_low'
    label 'demorigin_python'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(vcf)
    path popmap

    output:
    path "clonality_rbard.tsv"    , emit: tsv
    path "clonality_summary.json" , emit: json
    path "versions.yml"           , emit: versions

    script:
    def outgroup = params.outgroup_pop ? "--outgroup ${params.outgroup_pop}" : ''
    """
    clonality.py \\
        --vcf ${vcf} --popmap ${popmap} ${outgroup} \\
        --ploidy ${params.ploidy} \\
        --max-missing ${params.clonality_max_missing} \\
        --permutations ${params.clonality_permutations} \\
        --block-bp ${params.clonality_block_bp} \\
        --seed ${params.seed} \\
        --out clonality

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        clonality: \$(clonality.py --version)
    \$(py_versions.py python numpy)
    END_VERSIONS
    """

    stub:
    """
    printf 'population\\tn_samples\\trbard\\n' > clonality_rbard.tsv
    echo '{"populations": [], "flagged": []}' > clonality_summary.json
    echo '"${task.process}": {clonality: stub}' > versions.yml
    """
}
