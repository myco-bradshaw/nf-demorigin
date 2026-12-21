process GADMA_CI {
    tag "$meta.id"
    label 'process_medium'
    label 'demorigin_python'
    // inputs compared by content: a reused or re-run GADMA fit with identical models does not rerun the CIs
    cache 'deep'
    // CPU count reaches the script through the environment, not the script text, so changing
    // the CPU limit does not change the task hash (beforeScript is not hashed)
    beforeScript { "export DEMORIGIN_CPUS=${task.cpus}" }

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(models, stageAs: 'gadma_models/*'), path(fs), path(sfs_json), path(boot_dir)

    output:
    tuple val(meta), path("${meta.id}.ci.tsv"), path("${meta.id}.ci.json"), emit: ci
    path "versions.yml"                                                  , emit: versions

    script:
    """
    # one thread per process for every numerical library (parallelism: --cpus processes)
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
    gadma_ci.py \\
        --gadma-dir gadma_models --criterion ${params.model_criterion} --cpus \${DEMORIGIN_CPUS:-1} --fs ${fs} --bootstrap-dir ${boot_dir} \\
        --pops ${meta.pops.join(',')} \\
        ${params.ancestral != 'none' && params.ancestral_misid ? '--fold' : ''} \\
        --out ${meta.id}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gadma_ci: \$(gadma_ci.py --version)
    \$(py_versions.py python moments demes numpy)
END_VERSIONS
    """

    stub:
    """
    printf "parameter\\tkind\\tdescription\\tvalue\\tse_log\\tci95_low\\tci95_high\\n" > ${meta.id}.ci.tsv
    echo '{}' > ${meta.id}.ci.json
    echo '"${task.process}": {gadma_ci: stub}' > versions.yml
    """
}
