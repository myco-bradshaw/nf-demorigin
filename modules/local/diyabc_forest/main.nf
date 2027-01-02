// Random forests (abcranger) choosing between the histories of one DIYABC run, and whether its simulations fit the data.
process DIYABC_FOREST {
    tag "$question $run.name"
    label 'process_medium'
    label 'demorigin_diyabc'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(question), path(run), path(plan)

    output:
    tuple val(question), path("${run.name}.forest.json"), emit: json
    path "versions.yml"                                 , emit: versions

    script:
    """
    diyabc_forest.py --run ${run} --plan ${plan} --trees ${params.diyabc_trees} --threads ${task.cpus} --seed ${params.seed} \\
        --out ${run.name}.forest.json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        diyabc_forest: \$(diyabc_forest.py --version)
    \$(py_versions.py python numpy pyabcranger)
END_VERSIONS
    """

    stub:
    """
    touch ${run.name}.forest.json
    echo '"${task.process}": {diyabc_forest: stub}' > versions.yml
    """
}
