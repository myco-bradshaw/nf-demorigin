process MARKDUPLICATES {
    tag "$meta.id"
    label 'process_medium'
    label 'demorigin_calling'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(bams, stageAs: 'units/*')   // all sequencing units of one sample

    output:
    tuple val(meta), path("${meta.id}.md.bam"), path("${meta.id}.md.bam.bai"), emit: bam
    tuple val(meta), path("${meta.id}.md.metrics.txt")                       , emit: metrics
    tuple val(meta), path("${meta.id}.dedup_merged.json")                    , emit: dedup
    path "versions.yml"                                                       , emit: versions

    script:
    def xmx = task.memory ? "-Xmx${(task.memory.toMega() * 0.85) as long}m" : ''
    def inputs = (bams instanceof List ? bams : [bams]).collect { "-I ${it}" }.join(' ')
    // duplicates are flagged, not removed: HaplotypeCaller ignores flagged reads, and BAM_QC reports the rate
    """
    set -euo pipefail
    gatk_oom.sh gatk --java-options "${xmx}" MarkDuplicates ${inputs} \\
        -O ${meta.id}.md.bam -M ${meta.id}.md.metrics.txt \\
        --ASSUME_SORT_ORDER coordinate --VALIDATION_STRINGENCY LENIENT --TMP_DIR . --VERBOSITY WARNING \\
        --OPTICAL_DUPLICATE_PIXEL_DISTANCE ${params.optical_duplicate_distance}
    # merged pairs (own read groups, see BWAMEM2_MEM): re-mark duplicates by both molecule ends
    rc=0
    dedup_merged.py ${meta.id}.md.bam both_ends.bam --json ${meta.id}.dedup_merged.json --threads ${task.cpus} || rc=\$?
    if [ "\$rc" -eq 0 ]; then mv both_ends.bam ${meta.id}.md.bam
    elif [ "\$rc" -ne 3 ]; then exit "\$rc"; fi
    samtools index -@ ${task.cpus} ${meta.id}.md.bam

    printf '"%s":\\n    gatk4: %s\\n    dedup_merged: %s\\n' '${task.process}' "\$(gatk --version 2>/dev/null | grep -m1 'GATK' | sed 's/.*v//')" "\$(dedup_merged.py --version)" > versions.yml
    """

    stub:
    """
    touch ${meta.id}.md.bam ${meta.id}.md.bam.bai ${meta.id}.md.metrics.txt
    echo '{"merged_reads": 0}' > ${meta.id}.dedup_merged.json
    echo '"${task.process}": {gatk4: stub}' > versions.yml
    """
}
