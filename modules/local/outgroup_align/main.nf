process OUTGROUP_ALIGN {
    tag "$meta.id"
    label 'process_high'
    label 'demorigin_tools'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(reads_or_asm)   // meta.type: assembly | reads | bam
    path reference

    output:
    tuple val(meta), path("${meta.id}.bam"), path("${meta.id}.bam.bai"), emit: bam
    path "${meta.id}.flagstat.txt"                                     , emit: flagstat
    path "versions.yml"                                                , emit: versions

    script:
    // assemblies: asm20 tolerates ~up to 20% divergence; reads: short-read preset
    def preset = meta.type == 'assembly' ? 'asm20' : 'sr'
    if (meta.type == 'bam')
        """
        samtools sort -@ ${task.cpus} -o ${meta.id}.bam ${reads_or_asm}
        samtools index ${meta.id}.bam
        samtools flagstat ${meta.id}.bam > ${meta.id}.flagstat.txt

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            samtools: \$(samtools --version | head -n1 | sed 's/samtools //')
        END_VERSIONS
        """
    else
        """
        minimap2 -ax ${preset} -t ${task.cpus} ${reference} ${reads_or_asm} \\
            | samtools sort -@ ${task.cpus} -o ${meta.id}.bam -
        samtools index ${meta.id}.bam
        samtools flagstat ${meta.id}.bam > ${meta.id}.flagstat.txt

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            minimap2: \$(minimap2 --version)
            samtools: \$(samtools --version | head -n1 | sed 's/samtools //')
        END_VERSIONS
        """

    stub:
    """
    touch ${meta.id}.bam ${meta.id}.bam.bai ${meta.id}.flagstat.txt
    echo '"${task.process}": {minimap2: stub}' > versions.yml
    """
}
