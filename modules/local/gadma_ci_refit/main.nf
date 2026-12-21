process GADMA_CI_REFIT {
    tag "$meta.id"
    label 'process_medium'
    label 'process_long'
    label 'demorigin_python'
    // CPU count reaches the script through the environment, not the script text, so changing
    // the CPU limit does not change the task hash (beforeScript is not hashed)
    beforeScript { "export DEMORIGIN_CPUS=${task.cpus}" }

    conda "${moduleDir}/environment.yml"

    // one population set: every fit's summary + Godambe CIs (to pick the best exactly as the report
    // does) and the inputs needed to refit it
    input:
    tuple val(meta), path(summaries), path(cis), path(gadma_dirs), path(fs), path(boot_dirs)

    output:
    tuple val(meta), path("*.ci_refit.json"), path("*.ci_refit.tsv"), emit: ci
    path "versions.yml"                                              , emit: versions

    script:
    // finished refits are stored next to the GADMA checkpoints (local/shared filesystems only)
    def store = ''
    if (!(params.gadma_checkpoint_dir?.toString()?.toLowerCase() in ['none', 'false', 'off'])) {
        def ckp = file(params.gadma_checkpoint_dir ?: "${params.outdir}/gadma_checkpoints")
        if (ckp.toUri().scheme == 'file') store = "${ckp.toAbsolutePath()}/ci_refit"
    }
    """
    # one thread per process for every numerical library: parallelism comes from DEMORIGIN_CPUS processes, and
    # BLAS / OpenMP threads on top of them oversubscribed the CPUs (seen as >1000% CPU on a 2-CPU task)
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
    gadma_ci_refit.py \\
        --summaries ${summaries} --cis ${cis} \\
        --gadma-dirs ${gadma_dirs} --fs ${fs} --bootstrap-dirs ${boot_dirs} \\
        --criterion ${params.model_criterion} \\
        ${params.ancestral != 'none' && params.ancestral_misid ? '--fold' : ''} \\
        --bootstraps ${params.ci_refit_bootstraps} --maxiter ${params.ci_refit_maxiter} \\
        ${params.founder_tests ? '--founder-tests' : ''} \\
        --cpus \${DEMORIGIN_CPUS:-1} \\
        --store "${store}"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gadma_ci_refit: \$(gadma_ci_refit.py --version)
    \$(py_versions.py python moments demes numpy scipy)
END_VERSIONS
    """

    stub:
    """
    echo '{"status": "not_needed", "run_id": "${meta.id}"}' > ${meta.id}.ci_refit.json
    touch ${meta.id}.ci_refit.tsv
    echo '"${task.process}": {gadma_ci_refit: stub}' > versions.yml
    """
}
