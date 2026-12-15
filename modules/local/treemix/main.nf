process TREEMIX {
    tag "$meta.id"
    label 'process_medium'
    label 'demorigin_tools'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(frq)
    val root   // root population name, or '' for an unrooted tree

    output:
    tuple val(meta), path("treemix/*"), emit: results
    path "versions.yml"               , emit: versions

    script:
    def r = root ? "-root ${root}" : ''
    """
    mkdir -p treemix
    for m in \$(seq 0 ${params.treemix_max_m}); do
        treemix -i ${frq} -o treemix/m\$m -m \$m -k ${params.treemix_k} -se ${r} -global -seed ${params.seed} \\
            > treemix/m\$m.log 2>&1
    done

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        treemix: \$(treemix 2>&1 | grep -o 'TreeMix v\\. [0-9.]*' | sed 's/TreeMix v\\. //' || echo 1.13)
    END_VERSIONS
    """

    stub:
    """
    mkdir -p treemix && touch treemix/m0.llik
    echo '"${task.process}": {treemix: stub}' > versions.yml
    """
}
