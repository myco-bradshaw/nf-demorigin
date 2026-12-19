process BAM_QC {
    tag "$meta.id"
    label 'process_low'
    label 'demorigin_calling'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(bam), path(bai), path(fastp_json, stageAs: 'fastp/*'), path(dedup_json, stageAs: 'dedup/*')
    tuple path(fasta), path(fai), path(dict), path(index)

    output:
    tuple val(meta), path("${meta.id}.bam_qc.json"), emit: json
    path "versions.yml"          , emit: versions

    script:
    // run on the duplicate-marked BAM before damage masking, so damage is measured, not hidden
    """
    set -euo pipefail
    samtools stats -@ ${task.cpus} ${bam} > ${meta.id}.stats.txt
    bam_qc.py --bam ${bam} --stats ${meta.id}.stats.txt --fasta ${fasta} --fai ${fai} \\
        --sample ${meta.id} --population ${meta.population} --historical ${meta.historical} --year '${meta.year ?: ''}' \\
        --fastp ${fastp_json} --dedup ${dedup_json} \\
        --mask-mode ${params.damage_mask_bp == null ? 'auto' : params.damage_mask_bp} --mask-threshold ${params.damage_mask_threshold} --mask-max ${params.damage_mask_max} \\
        --out ${meta.id}

    printf '"%s":\\n    bam_qc: %s\\n    samtools: %s\\n    pysam: %s\\n' '${task.process}' "\$(bam_qc.py --version)" \\
        "\$(samtools --version | head -n1 | sed 's/samtools //')" "\$(python -c 'import pysam; print(pysam.__version__)')" > versions.yml
    """

    stub:
    """
    echo '{"sample": "${meta.id}", "population": "${meta.population}", "historical": ${meta.historical}, "mask_bp": ${meta.historical ? (params.damage_mask_bp == null ? 3 : params.damage_mask_bp) : 0}}' > ${meta.id}.bam_qc.json
    echo '"${task.process}": {bam_qc: stub}' > versions.yml
    """
}
