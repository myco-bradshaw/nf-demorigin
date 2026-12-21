process MUSEUM_BIAS {
    tag "$meta.id"
    label 'process_medium'
    label 'process_long'
    label 'demorigin_gadma'
    // CPU count through the environment (beforeScript is not hashed), as in GADMA_CI_REFIT
    beforeScript { "export DEMORIGIN_CPUS=${task.cpus}" }

    conda "${moduleDir}/environment.yml"

    // one population set: every fit's summary (+ CIs, to pick the best as the report does), its GADMA
    // output and spectrum; the analysed samples and their collection years
    input:
    tuple val(meta), path(summaries), path(gadma_dirs), path(fs)
    path cis
    path popmap
    path years
    path haploid       // haploid sample names ([] = none)

    output:
    tuple val(meta), path("*.museum_bias.json"), path("*.museum_bias.tsv"), emit: bias
    path "versions.yml"                                                    , emit: versions

    script:
    // generation time: the fixed value, else the geometric middle of the range (the bias is a ratio of
    // split times, insensitive to the exact value as long as old samples sit at the right depth)
    def gr = params.generation_time_range ? params.generation_time_range.toString().split(',').collect { it as double } : null
    def g  = params.generation_time ?: (gr ? Math.sqrt(gr[0] * gr[1]) : 1)
    def cis_arg = cis ? "--cis ${cis}" : ''
    """
    # one thread per process for every numerical library: parallelism comes from DEMORIGIN_CPUS processes, and
    # BLAS / OpenMP threads on top of them oversubscribed the CPUs (seen as >1000% CPU on a 2-CPU task)
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
    museum_bias.py \\
        --summaries ${summaries} ${cis_arg} --gadma-dirs ${gadma_dirs} --fs ${fs} \\
        --popmap ${popmap} --years ${years} \\
        --generation-time ${g} --mutation-rate ${params.mutation_rate ?: params.mutation_rate_default} \\
        --recombination-rate ${params.museum_bias_recombination_rate} \\
        --reps ${params.museum_bias_reps} --sim-bp ${params.museum_bias_sim_bp} --maxiter ${params.museum_bias_maxiter} --refit-params ${params.museum_bias_refit} \\
        --ploidy ${params.ploidy in ['haploid', '1'] ? 1 : 2} ${haploid ? "--haploid ${haploid}" : ''} \\
        --criterion ${params.model_criterion} \\
        ${params.ancestral != 'none' && params.ancestral_misid ? '--fold' : ''} \\
        --cpus \${DEMORIGIN_CPUS:-1} --seed ${params.seed}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        museum_bias: \$(museum_bias.py --version)
    \$(py_versions.py python msprime moments demes numpy)
END_VERSIONS
    """

    stub:
    """
    echo '{"set_id": "${meta.id}", "status": "skipped", "reason": "stub"}' > ${meta.id}.museum_bias.json
    touch ${meta.id}.museum_bias.tsv
    echo '"${task.process}": {museum_bias: stub}' > versions.yml
    """
}
