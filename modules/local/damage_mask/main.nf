process DAMAGE_MASK {
    tag "${meta.id} (${meta.mask_bp} bp)"
    label 'process_low'
    label 'demorigin_calling'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(bam), path(bai)
    tuple path(fasta), path(fai), path(dict), path(index)

    output:
    tuple val(meta), path("${meta.id}.masked.bam"), path("${meta.id}.masked.bam.bai"), emit: bam
    tuple val(meta), path("${meta.id}.mask.json")                                  , emit: stats
    path "versions.yml"                                                             , emit: versions

    script:
    // n = this sample's damage tail, chosen by BAM_QC (bin/bam_qc.py, --damage_mask_bp). Within it,
    // --damage_mask_mode aware gives quality 0 only to T over reference C (5') / A over G (3' of merged
    // reads); 'symmetric' to every read at reference C/T (5') / G/A (3') positions, the same for both
    // alleles; 'all' to every tail base (see bin/mask_damage.py for the trade-off).
    """
    set -euo pipefail
    mask_damage.py ${bam} ${meta.id}.masked.bam --fasta ${fasta} --bp ${meta.mask_bp} \\
        --mode ${params.damage_mask_mode} --json ${meta.id}.mask.json --threads ${task.cpus}
    samtools index ${meta.id}.masked.bam

    printf '"%s":\\n    mask_damage: %s\\n    pysam: %s\\n' '${task.process}' "\$(mask_damage.py --version)" \\
        "\$(python -c 'import pysam; print(pysam.__version__)')" > versions.yml
    """

    stub:
    """
    touch ${meta.id}.masked.bam ${meta.id}.masked.bam.bai
    echo '{"bases_masked": 0}' > ${meta.id}.mask.json
    echo '"${task.process}": {mask_damage: stub}' > versions.yml
    """
}
