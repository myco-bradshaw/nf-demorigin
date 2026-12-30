// Which rooted tree does a set of three populations support? Read from the spectrum GADMA is fitted to, before any fit.
process TREE_CHECK {
    tag "$meta.set_id"
    label 'process_single'
    label 'demorigin_python'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(fs), path(boot_dir)

    output:
    tuple val(meta), path("${meta.set_id}.tree_check.json"), emit: json
    tuple val(meta), path("${meta.set_id}.tree_check.tsv") , emit: tsv
    path "versions.yml"                                    , emit: versions

    script:
    """
    tree_check.py --fs ${fs} --bootstrap ${boot_dir} --set-id ${meta.set_id} \\
        --min-support ${params.tree_min_support} --out ${meta.set_id}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        tree_check: \$(tree_check.py --version)
    \$(py_versions.py python numpy)
END_VERSIONS
    """

    stub:
    def json = groovy.json.JsonOutput.toJson([ set_id: meta.set_id, populations: meta.pops, status: 'clear',
                                               first: meta.pops[0], keep_first: [ meta.pops[0] ] ])
    """
    echo '${json}' > ${meta.set_id}.tree_check.json
    touch ${meta.set_id}.tree_check.tsv
    echo '"${task.process}": {tree_check: stub}' > versions.yml
    """
}
