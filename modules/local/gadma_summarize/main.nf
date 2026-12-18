process GADMA_SUMMARIZE {
    tag "$meta.id"
    label 'process_single'
    label 'demorigin_python'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(gadma_dir), path(fs), path(sfs_json)

    output:
    tuple val(meta), path("${meta.id}.summary.json")        , emit: json
    tuple val(meta), path("${meta.id}.summary.demes.yml"), optional: true, emit: demes
    tuple val(meta), path("${meta.id}*.png")     , optional: true, emit: pngs
    path "versions.yml"                                     , emit: versions

    script:
    def gt = params.generation_time ? "--generation-time ${params.generation_time}" : ''
    """
    export MPLBACKEND=Agg
    summarize_gadma.py \\
        --gadma-dir ${gadma_dir} --fs ${fs} --sfs-json ${sfs_json} \\
        --set-id ${meta.set_id} --order-id ${meta.order_id} \\
        --run-id ${meta.id} --model-id ${meta.model_id ?: 'default'} \\
        --final-structure ${meta.final_structure ?: 'default'} ${meta.no_migrations ? '--no-migrations' : ''} \\
        --criterion ${params.model_criterion} ${gt} \\
        ${params.ancestral != 'none' && params.ancestral_misid ? '--misid' : ''} \\
        ${(params.mutation_rate ?: params.mutation_rate_default) && (params.sequence_length || params.callable_length || params.input) ? '' : '--scaled-units'} \\
        --out ${meta.id}.summary

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        summarize_gadma: \$(summarize_gadma.py --version)
    \$(py_versions.py python demes demesdraw moments matplotlib)
    END_VERSIONS
    """

    stub:
    """
    echo '{"set_id": "${meta.set_id}", "order_id": "${meta.order_id}"}' > ${meta.id}.summary.json
    touch ${meta.id}.summary.tubes.png
    echo '"${task.process}": {summarize_gadma: stub}' > versions.yml
    """
}
