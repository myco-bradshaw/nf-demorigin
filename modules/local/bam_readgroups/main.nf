process BAM_READGROUPS {
    tag "${meta.id}.${meta.unit}"
    label 'process_low'
    label 'demorigin_calling'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(bam)
    tuple path(fasta), path(fai), path(dict), path(index)

    output:
    tuple val(meta), path("${prefix}.bam"), emit: bam
    path "versions.yml"                   , emit: versions

    script:
    prefix = "${meta.id}.${meta.unit}.rg"
    // A supplied BAM/CRAM keeps its alignments. Its read groups are kept too, so a BAM holding several
    // libraries keeps them apart for duplicate marking; only the sample name (SM) is set to the
    // samplesheet's, a missing LB becomes the sample name, and reads without a read group get one.
    // With a samplesheet `library` (or no read groups at all) every read gets one new read group with
    // that library instead.
    def lib = meta.library ?: meta.id
    """
    set -euo pipefail
    # (header to a file first: under pipefail, `samtools view -H | grep -q` can fail on SIGPIPE)
    samtools view -H ${bam} > input_header.sam
    # fail fast if the BAM was aligned to a different genome build
    check_contigs.py --fai ${fai} --sam-header input_header.sam --label '${meta.id} (${bam.name})'
    if [ "${meta.library_given ? 'true' : 'false'}" = "true" ] || ! grep -q '^@RG' input_header.sam; then
        samtools addreplacerg -@ ${task.cpus} --reference ${fasta} -m overwrite_all \\
            -r 'ID:${meta.id}.${meta.unit}' -r 'SM:${meta.id}' -r 'LB:${lib}' -r 'PL:ILLUMINA' \\
            -o unsorted.bam ${bam}
        samtools sort -@ ${task.cpus} -m 1G -o ${prefix}.bam unsorted.bam
    else
        samtools addreplacerg -@ ${task.cpus} --reference ${fasta} -m orphan_only \\
            -r 'ID:${meta.id}.${meta.unit}.orphan' -r 'SM:${meta.id}' -r 'LB:${lib}' -r 'PL:ILLUMINA' \\
            -o unsorted.bam ${bam}
        samtools sort -@ ${task.cpus} -m 1G -o sorted.bam unsorted.bam
        samtools view -H sorted.bam | awk -v sm='${meta.id}' -v lb='${lib}' 'BEGIN{OFS="\\t"}
            /^@RG/ { hs=0; hl=0
                     for (i = 2; i <= NF; i++) { if (\$i ~ /^SM:/) { \$i = "SM:" sm; hs=1 } if (\$i ~ /^LB:/) hl=1 }
                     if (!hs) \$0 = \$0 "\\tSM:" sm
                     if (!hl) \$0 = \$0 "\\tLB:" lb }
            { print }' > header.sam
        samtools reheader header.sam sorted.bam > ${prefix}.bam
        rm -f sorted.bam
    fi
    rm -f unsorted.bam
    samtools view -H ${prefix}.bam | grep '^@RG' >&2

    printf '"%s":\\n    samtools: %s\\n    check_contigs: %s\\n' '${task.process}' "\$(samtools --version | head -n1 | sed 's/samtools //')" "\$(check_contigs.py --version)" > versions.yml
    """

    stub:
    prefix = "${meta.id}.${meta.unit}.rg"
    """
    touch ${prefix}.bam
    echo '"${task.process}": {samtools: stub}' > versions.yml
    """
}
