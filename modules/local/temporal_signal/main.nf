process TEMPORAL_SIGNAL {
    tag "temporal_signal"
    label 'process_low'
    label 'demorigin_python'

    conda "${moduleDir}/environment.yml"

    input:
    path vcf          // site-QC'd VCF with all SNPs (the script keeps transversions itself)
    path popmap
    path years        // sample,year
    path callable     // callable_sites.json, or [] -> --callable_length
    path haploid      // haploid sample names, or []

    output:
    path "temporal_signal.json"        , emit: json
    path "temporal_signal_samples.tsv" , emit: samples
    path "versions.yml"                , emit: versions

    script:
    def outgroup = params.outgroup_pop ? "--outgroup ${params.outgroup_pop}" : ''
    def anc      = params.ancestral == 'aa' ? 'aa' : 'outgroup'
    def hap      = haploid ? "--haploid ${haploid}" : ''
    // the rate range under test, per site per year: fast end = fastest mutation rate / shortest generation
    def mur = params.mutation_rate_range ?: (params.mutation_rate ? null : params.mutation_rate_default_range)
    def gr  = params.generation_time_range ?: (params.generation_time ? "${params.generation_time},${params.generation_time}" : null)
    def rr  = ''
    if (mur && gr) {
        def m = mur.toString().split(',').collect { it.trim() as double }.sort()
        def g = gr.toString().split(',').collect { it.trim() as double }.sort()
        rr = "--rate-range ${m[0] / g[1]},${m[1] / g[0]}"
    }
    def L = params.callable_length ? "--callable-bp ${params.callable_length}" :
            callable ? "--callable-bp \$(python -c \"import json; print(json.load(open('${callable}'))['joint_callable_bp'])\")" : ''
    """
    temporal_signal.py \\
        --vcf ${vcf} --popmap ${popmap} --years ${years} \\
        --ancestral ${anc} ${outgroup} ${hap} ${L} ${rr} \\
        --block-bp ${params.temporal_block_bp} \\
        --bootstrap ${params.temporal_bootstrap} --permutations ${params.temporal_permutations} \\
        --min-span ${params.temporal_min_span} --seed ${params.seed} \\
        --out temporal_signal

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        temporal_signal: \$(temporal_signal.py --version)
    \$(py_versions.py python numpy)
    END_VERSIONS
    """

    stub:
    """
    echo '{"usable": false, "verdict": "stub"}' > temporal_signal.json
    printf 'sample\\tpopulation\\tyear\\ttransversion_sites_called\\tderived_share\\tused\\n' > temporal_signal_samples.tsv
    echo '"${task.process}": {temporal_signal: stub}' > versions.yml
    """
}
