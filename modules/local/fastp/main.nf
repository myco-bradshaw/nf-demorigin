process FASTP {
    tag "${meta.id}.${meta.unit}"
    label 'process_medium'
    label 'demorigin_calling'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(reads)   // meta: id, unit, single_end, historical

    output:
    tuple val(meta), path("${prefix}.merged.fastq.gz"), path("${prefix}.R{1,2}.fastq.gz"), emit: reads   // merged is empty unless historical PE
    tuple val(meta), path("${prefix}.fastp.json"), emit: json
    path "${prefix}.fastp.html", emit: html
    path "versions.yml"        , emit: versions

    script:
    prefix = "${meta.id}.${meta.unit}"
    def minlen = meta.historical ? params.historical_min_read_length : params.min_read_length
    def ver = "printf '\"%s\":\\n    fastp: %s\\n' '${task.process}' \"\$(fastp --version 2>&1 | sed 's/fastp //')\" > versions.yml"
    def common = "--thread ${task.cpus} --length_required ${minlen} --json ${prefix}.fastp.json --html ${prefix}.fastp.html ${params.fastp_extra_args ?: ''}"
    if (meta.single_end)
        """
        fastp ${common} -i ${reads[0]} -o ${prefix}.R1.fastq.gz
        : | gzip > ${prefix}.merged.fastq.gz
        : | gzip > ${prefix}.R2.fastq.gz
        ${ver}
        """
    else if (meta.historical)
        // museum DNA: short fragments read through into the adapter; merging the overlapping pairs recovers
        // each molecule once, with both of its (damage-prone) ends, and corrects overlap mismatches
        """
        fastp ${common} --detect_adapter_for_pe --correction \\
            -i ${reads[0]} -I ${reads[1]} \\
            --merge --merged_out ${prefix}.merged.fastq.gz \\
            -o ${prefix}.R1.fastq.gz -O ${prefix}.R2.fastq.gz
        ${ver}
        """
    else
        """
        fastp ${common} --detect_adapter_for_pe \\
            -i ${reads[0]} -I ${reads[1]} -o ${prefix}.R1.fastq.gz -O ${prefix}.R2.fastq.gz
        : | gzip > ${prefix}.merged.fastq.gz
        ${ver}
        """

    stub:
    prefix = "${meta.id}.${meta.unit}"
    """
    for f in merged R1 R2; do : | gzip > ${prefix}.\$f.fastq.gz; done
    echo '{"summary":{"before_filtering":{"total_reads":0},"after_filtering":{"total_reads":0}}}' > ${prefix}.fastp.json
    touch ${prefix}.fastp.html
    echo '"${task.process}": {fastp: stub}' > versions.yml
    """
}

