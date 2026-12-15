process GVCF_PREPARE {
    tag "$meta.id"
    label 'process_single'
    label 'demorigin_calling'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(gvcf, stageAs: 'in/*'), path(tbi, stageAs: 'in/*')   // tbi: [] when none sits next to the GVCF
    tuple path(fasta), path(fai), path(dict), path(index)

    output:
    tuple val(meta), path("${meta.id}.g.vcf.gz"), path("${meta.id}.g.vcf.gz.tbi"), emit: gvcf
    path "versions.yml"                                                         , emit: versions

    script:
    // an existing per-sample GVCF (samplesheet gvcf column): linked under the sample name, indexed if needed.
    // GenomicsDBImport takes the sample name from the sample map, so a different name inside the file is fine.
    """
    set -euo pipefail
    # fail fast if the GVCF was called against a different genome build, or holds several samples
    bcftools view -h ${gvcf} > input_header.vcf
    check_contigs.py --fai ${fai} --vcf-header input_header.vcf --label '${meta.id} (${gvcf.name})'
    n=\$(bcftools query -l ${gvcf} | wc -l)
    if [ "\$n" -ne 1 ]; then echo "ERROR: ${meta.id}: a gvcf row needs a single-sample GVCF (found \$n samples)" >&2; exit 1; fi
    ln -s ${gvcf} ${meta.id}.g.vcf.gz
    if [ -n "${tbi}" ] && [ -f "${tbi}" ]; then
        ln -s ${tbi} ${meta.id}.g.vcf.gz.tbi
    else
        gatk IndexFeatureFile -I ${meta.id}.g.vcf.gz --verbosity WARNING
    fi

    printf '"%s":\\n    gatk4: %s\\n' '${task.process}' "\$(gatk --version 2>/dev/null | grep -m1 'GATK' | sed 's/.*v//')" > versions.yml
    """

    stub:
    """
    touch ${meta.id}.g.vcf.gz ${meta.id}.g.vcf.gz.tbi
    echo '"${task.process}": {gatk4: stub}' > versions.yml
    """
}
