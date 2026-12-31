process PREPARE_REFERENCE {
    tag "${fasta.name}"
    label 'process_medium'
    label 'demorigin_calling'
    // indexing a 50 Mb genome takes minutes; content-compared so a touched/re-staged FASTA is not re-indexed
    cache 'deep'

    conda "${moduleDir}/environment.yml"

    input:
    path fasta, stageAs: "input_reference/*"

    output:
    tuple path("reference.fa"), path("reference.fa.fai"), path("reference.dict"), path("reference.fa.{0123,amb,ann,bwt.2bit.64,pac}"), emit: ref
    path "versions.yml", emit: versions

    script:
    """
    set -euo pipefail
    # bwa-mem2 and GATK need an uncompressed FASTA with a .fai and .dict next to it
    case "${fasta}" in
        *.gz) gzip -cd ${fasta} > reference.fa ;;
        *)    cp -L ${fasta} reference.fa ;;
    esac
    samtools faidx reference.fa
    # .bai and .tbi indexes, which GATK needs, end at 2^29 bp: say so now, not after the mapping
    long=\$(awk '\$2 > 536870912 {printf "%s%s (%.0f Mb)", s, \$1, \$2/1e6; s=", "}' reference.fa.fai)
    if [ -n "\$long" ]; then
        echo "ERROR: GATK cannot index sequences over 536 Mb: \$long." >&2
        echo "  Split them in the reference (for example into arms, at a run of Ns), or call variants elsewhere and start from --vcf." >&2
        exit 1
    fi
    gatk CreateSequenceDictionary -R reference.fa -O reference.dict --VERBOSITY ERROR
    bwa-mem2 index reference.fa

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(samtools --version | head -n1 | sed 's/samtools //')
        gatk4: \$(gatk --version 2>/dev/null | grep -m1 'GATK' | sed 's/.*v//')
        bwa-mem2: \$(bwa-mem2 version 2>/dev/null | tail -1)
END_VERSIONS
    """

    stub:
    """
    touch reference.fa reference.fa.fai reference.dict reference.fa.0123 reference.fa.amb reference.fa.ann reference.fa.bwt.2bit.64 reference.fa.pac
    echo '"${task.process}": {gatk4: stub}' > versions.yml
    """
}
