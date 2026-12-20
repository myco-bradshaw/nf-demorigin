process BWAMEM2_MEM {
    tag "${meta.id}.${meta.unit}"
    label 'process_high_calling'
    label 'demorigin_calling'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(merged, stageAs: 'merged/*'), path(pairs)   // merged: assets/empty.fastq.gz unless historical paired-end
    tuple path(fasta), path(fai), path(dict), path(index)

    output:
    tuple val(meta), path("${prefix}.bam"), emit: bam
    path "versions.yml"                   , emit: versions

    script:
    prefix = "${meta.id}.${meta.unit}"
    def rg  = "@RG\\tID:${meta.id}.${meta.unit}\\tSM:${meta.id}\\tLB:${meta.library ?: meta.id}\\tPL:ILLUMINA"
    // merged pairs get their own read group (same sample and library) so MARKDUPLICATES can find them
    // and mark their duplicates by both molecule ends (bin/dedup_merged.py)
    def rgm = "@RG\\tID:${meta.id}.${meta.unit}.merged\\tSM:${meta.id}\\tLB:${meta.library ?: meta.id}\\tPL:ILLUMINA"
    def sort_threads = Math.max(1, task.cpus.intdiv(4))
    def pl = pairs instanceof List ? pairs : [ pairs ]   // one file for single-end reads
    """
    set -euo pipefail
    nonempty() { [ -n "\$(gzip -cd "\$1" 2>/dev/null | head -c1)" ]; }
    # (the counter is bumped outside the pipeline: pipeline stages run in subshells)
    map() { local rgl="\$1"; shift; local out="part.\$n.bam"; n=\$((n + 1)); bwa-mem2 mem -t ${task.cpus} -R "\$rgl" ${fasta} "\$@" | samtools sort -@ ${sort_threads} -m 1G -o "\$out" -; }
    # bwa-mem2 needs both reads of a pair to carry the same name. SRA downloads often give them a mate
    # suffix after the spot number (@SRR123.45.1 / @SRR123.45.2: fasterq-dump/fastq-dump with read IDs),
    # which bwa-mem2 does not strip, so it stops with "paired reads have different names".
    # mates FILE M: the reads with a trailing /M, or .M after a spot number, removed from their names
    firstname() { gzip -cd "\$1" 2>/dev/null | head -n1 | awk '{ print \$1 }'; }
    strip='function s(n) { if (n ~ ("/" m "\$") || n ~ ("[.][0-9]+[.]" m "\$")) n = substr(n, 1, length(n) - 2); return n }'
    mates() { gzip -cd "\$1" | awk -v m="\$2" "\$strip"' NR % 4 == 1 { print s(\$1); next } { print }'; }
    stripped() { echo "\$1" | awk -v m="\$2" "\$strip"' { print s(\$1) }'; }
    n=0
    r1=${pl[0]}; r2=${pl.size() > 1 ? pl[1] : ''}
    # unmerged pairs (or single-end reads)
    if nonempty "\$r1"; then
        if [ -n "\$r2" ] && nonempty "\$r2"; then
            n1=\$(firstname "\$r1" || true); n2=\$(firstname "\$r2" || true)
            if [ -z "\$n1" ] || [ -z "\$n2" ]; then
                echo "ERROR: ${prefix}: cannot read the first read name of \$r1 or \$r2" >&2; exit 1
            elif [ "\$n1" = "\$n2" ]; then
                map '${rg}' "\$r1" "\$r2"
            elif [ "\$(stripped "\$n1" 1)" = "\$(stripped "\$n2" 2)" ]; then
                echo "read names carry mate suffixes (\$n1 / \$n2): removing them for mapping" >&2
                # the reads are streamed, so test the files first: a damaged file would otherwise just end early
                gzip -t "\$r1" "\$r2"
                map '${rg}' <(mates "\$r1" 1) <(mates "\$r2" 2)
            else
                echo "ERROR: ${prefix}: read 1 and read 2 do not start with the same read (\$n1 / \$n2)." >&2
                echo "  The two FASTQ files of a pair must list the same reads in the same order; check that" >&2
                echo "  fastq_1 / fastq_2 belong together and that neither file was filtered or sorted on its own." >&2
                exit 1
            fi
        else
            map '${rg}' "\$r1"
        fi
    fi
    # overlapping pairs merged by fastp (historical specimens): mapped as single fragments
    if nonempty ${merged}; then map '${rgm}' ${merged}; fi
    if [ "\$n" -eq 0 ]; then
        echo "ERROR: no reads left for ${prefix} after trimming (check --min_read_length / --historical_min_read_length)" >&2
        exit 1
    fi
    if [ "\$n" -eq 1 ]; then mv part.0.bam ${prefix}.bam; else samtools merge -@ ${task.cpus} -c -p ${prefix}.bam part.*.bam; fi

    printf '"%s":\\n    bwa-mem2: %s\\n    samtools: %s\\n' '${task.process}' "\$(bwa-mem2 version 2>/dev/null | tail -1)" "\$(samtools --version | head -n1 | sed 's/samtools //')" > versions.yml
    """

    stub:
    prefix = "${meta.id}.${meta.unit}"
    """
    touch ${prefix}.bam
    echo '"${task.process}": {bwa-mem2: stub}' > versions.yml
    """
}
