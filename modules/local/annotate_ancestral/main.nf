process ANNOTATE_ANCESTRAL {
    tag "$meta.id"
    label 'process_medium'
    label 'demorigin_tools'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(vcf)
    path reference
    val  og_specs                 // list of "name:type" in the same order as bams
    path bams, stageAs: 'og/*'
    path bais, stageAs: 'og/*'

    output:
    tuple val(meta), path("${meta.id}.aa.vcf.gz"), emit: vcf
    path "ancestral/*"                           , emit: summary
    path "versions.yml"                          , emit: versions

    script:
    def pile = og_specs.collect { s -> def (n, t) = s.split(':'); "${n}=ancestral/${n}.pileup.tsv:${t}" }.join(' ')
    """
    mkdir -p ancestral
    samtools faidx ${reference}
    bcftools view -v snps -m2 -M2 ${vcf} -Ou | bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\n' > sites.tsv
    cut -f1,2 sites.tsv > positions.tsv
    for spec in ${og_specs.join(' ')}; do
        name=\${spec%%:*}; type=\${spec##*:}
        q=13; [ "\$type" = "assembly" ] && q=0   # assembly alignments carry no base qualities
        bcftools mpileup -f ${reference} -T positions.tsv -a AD,DP -B -Q \$q -q ${params.outgroup_min_mapq} \\
            --max-depth 2000 og/\$name.bam \\
            | bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t[%AD]\\n' > ancestral/\$name.pileup.tsv
    done
    ancestral_alleles.py --sites sites.tsv --pileup ${pile} \\
        --min-depth ${params.outgroup_min_depth} --min-frac 0.9 --out ancestral/ancestral_alleles
    bgzip -c ancestral/ancestral_alleles.aa.tsv > aa.tsv.gz
    tabix -s1 -b2 -e2 aa.tsv.gz
    echo '##INFO=<ID=AA,Number=1,Type=String,Description="Ancestral allele from outgroup(s): ${og_specs.collect{ it.split(':')[0] }.join(', ')}">' > aa.hdr
    bcftools annotate -a aa.tsv.gz -c CHROM,POS,INFO/AA -h aa.hdr ${vcf} -Oz -o ${meta.id}.aa.vcf.gz
    rm -f ancestral/*.pileup.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version 2>&1 | head -n1 | sed 's/^.*bcftools //; s/ .*\$//')
        ancestral_alleles: \$(ancestral_alleles.py --version)
    END_VERSIONS
    """

    stub:
    """
    mkdir -p ancestral && cp ${vcf} ${meta.id}.aa.vcf.gz && touch ancestral/ancestral_alleles.summary.tsv
    echo '"${task.process}": {bcftools: stub}' > versions.yml
    """
}
