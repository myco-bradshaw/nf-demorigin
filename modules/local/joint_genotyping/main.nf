process JOINT_GENOTYPING {
    tag "cohort (${samples.size()} samples)"
    label 'process_medium'
    label 'process_long'
    label 'demorigin_calling'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(samples), path(gvcfs, stageAs: 'gvcf/*'), path(tbis, stageAs: 'gvcf/*')
    tuple path(fasta), path(fai), path(dict), path(index)

    output:
    tuple val(cohort_meta), path("${params.cohort_name}.vcf.gz"), emit: vcf
    path "${params.cohort_name}.vcf.gz.tbi"                                     , emit: tbi
    path "versions.yml"                                                          , emit: versions

    script:
    cohort_meta = [id: params.cohort_name]
    // GenomicsDB works largely in native memory outside the Java heap: leave it ~30%
    def xmx = task.memory ? "-Xmx${(task.memory.toMega() * 0.7) as long}m" : ''
    def gl = gvcfs instanceof List ? gvcfs : [gvcfs]
    def map = [samples, gl].transpose().collect { s, g -> "${s}\\t${g}" }.join('\\n')
    // one job: every contig of the reference goes into one GenomicsDB workspace (small contigs are
    // packed into shared partitions, so assemblies with thousands of contigs stay workable)
    """
    set -euo pipefail
    printf '${map}\\n' > sample_map.tsv
    awk -v OFS='\\t' '{print \$1, 0, \$2}' ${fai} > intervals.bed
    gatk_oom.sh gatk --java-options "${xmx}" GenomicsDBImport \\
        --sample-name-map sample_map.tsv --genomicsdb-workspace-path genomicsdb \\
        -L intervals.bed --merge-contigs-into-num-partitions 25 \\
        --batch-size 50 --reader-threads ${task.cpus} --tmp-dir . --verbosity WARNING
    gatk_oom.sh gatk --java-options "${xmx}" GenotypeGVCFs \\
        -R ${fasta} -V gendb://genomicsdb -O ${params.cohort_name}.vcf.gz \\
        --tmp-dir . --verbosity WARNING ${params.genotype_extra_args ?: ''}
    rm -rf genomicsdb

    printf '"%s":\\n    gatk4: %s\\n' '${task.process}' "\$(gatk --version 2>/dev/null | grep -m1 'GATK' | sed 's/.*v//')" > versions.yml
    """

    stub:
    cohort_meta = [id: params.cohort_name]
    """
    cp ${projectDir}/tests/data/raw.vcf.gz ${params.cohort_name}.vcf.gz
    touch ${params.cohort_name}.vcf.gz.tbi
    echo '"${task.process}": {gatk4: stub}' > versions.yml
    """
}
