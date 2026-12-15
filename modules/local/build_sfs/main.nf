process BUILD_SFS {
    tag "$meta.id"
    label 'process_single'
    label 'demorigin_python'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(vcf)
    path popmap

    output:
    tuple val(meta), path("${meta.id}.fs"), path("${meta.id}.json"), emit: sfs
    tuple val(meta), path("${meta.id}_bootstrap")                 , emit: boot
    path "versions.yml"                                            , emit: versions

    script:
    def outgroup = params.outgroup_pop ? "--outgroup ${params.outgroup_pop}" : ''
    def proj     = meta.projections ? "--projections ${meta.projections}" :
                   params.projections ? "--projections ${params.projections}" : '--projections auto'
    """
    demorigin_tools.py sfs \\
        --vcf ${vcf} --popmap ${popmap} \\
        --pops ${meta.pops.join(',')} \\
        --ancestral ${params.ancestral} ${outgroup} --ploidy ${params.ploidy} \\
        ${proj} \\
        --bootstrap ${params.n_bootstrap} --block-bp ${params.bootstrap_block_bp} --seed ${params.seed} \\
        --out ${meta.id}
    mkdir -p ${meta.id}_bootstrap

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        demorigin_tools: \$(demorigin_tools.py --version)
    \$(py_versions.py python numpy moments)
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.fs
    mkdir -p ${meta.id}_bootstrap
    echo '{"pops": ${groovy.json.JsonOutput.toJson(meta.pops)}}' > ${meta.id}.json
    echo '"${task.process}": {demorigin_tools: stub}' > versions.yml
    """
}
