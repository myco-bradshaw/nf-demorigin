process HAPLOTYPECALLER {
    tag "$meta.id"
    label 'process_medium'
    label 'process_long'
    label 'demorigin_calling'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(bam), path(bai)
    tuple path(fasta), path(fai), path(dict), path(index)

    output:
    tuple val(meta), path("${meta.id}.g.vcf.gz"), path("${meta.id}.g.vcf.gz.tbi"), emit: gvcf
    path "versions.yml"                                                         , emit: versions

    script:
    // pair-HMM and assembly also use memory outside the Java heap
    def xmx = task.memory ? "-Xmx${(task.memory.toMega() * 0.8) as long}m" : ''
    // per-sample ploidy from the samplesheet (haploid cultures among dikaryotic fruiting bodies), else --ploidy
    def ploidy = meta.ploidy ?: (params.ploidy in ['haploid', '1'] ? 1 : 2)
    """
    set -euo pipefail
    gatk_oom.sh gatk --java-options "${xmx}" HaplotypeCaller \\
        -R ${fasta} -I ${bam} -O ${meta.id}.g.vcf.gz -ERC GVCF \\
        --sample-ploidy ${ploidy} \\
        --native-pair-hmm-threads ${task.cpus} \\
        --min-base-quality-score ${params.hc_min_base_quality} \\
        --minimum-mapping-quality ${params.hc_min_mapq} \\
        --tmp-dir . --verbosity WARNING ${params.hc_extra_args ?: ''}

    printf '"%s":\\n    gatk4: %s\\n' '${task.process}' "\$(gatk --version 2>/dev/null | grep -m1 'GATK' | sed 's/.*v//')" > versions.yml
    """

    stub:
    """
    touch ${meta.id}.g.vcf.gz ${meta.id}.g.vcf.gz.tbi
    echo '"${task.process}": {gatk4: stub}' > versions.yml
    """
}
