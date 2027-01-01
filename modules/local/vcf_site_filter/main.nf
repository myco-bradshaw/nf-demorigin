process VCF_SITE_FILTER {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/bcftools:1.20--h8b25389_0' :
        'biocontainers/bcftools:1.20--h8b25389_0' }"

    input:
    tuple val(meta), path(vcf)
    path haploid            // haploid sample names, one per line ([] = none)

    output:
    tuple val(meta), path("${prefix}.vcf.gz"), path("${prefix}.vcf.gz.csi"), emit: vcf
    path "${prefix}.site_filter_summary.tsv"                                , emit: summary
    path "${prefix}.stats.txt"                                              , emit: stats
    path "versions.yml"                                                     , emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}.sitefilt"
    def haploid_mask = "${params.ploidy}" in ['haploid', '1'] ? 'true' : 'false'
    """
    set -euo pipefail
    t=${task.cpus}
    in=${vcf}
    bcftools view -h "\$in" > header.txt
    hdr() { grep -q "^##\$1=<ID=\$2," header.txt; }
    count() { bcftools index -n "\$1"; }
    printf "step\\tsites_remaining\\tdescription\\n" > ${prefix}.site_filter_summary.tsv
    log() { printf "%s\\t%s\\t%s\\n" "\$1" "\$(count \$2)" "\$3" >> ${prefix}.site_filter_summary.tsv; }

    # 0. input
    bcftools view --threads \$t "\$in" -Ob -o s0.bcf && bcftools index s0.bcf
    log input s0.bcf "raw VCF"
    # the statistics read one or two alleles per genotype
    ploidy=\$(bcftools query -f '[%GT\\n]' s0.bcf 2> /dev/null | head -n 200000 | awk '{n=split(\$1, a, /[\\/|]/); if (n > m) m = n} END {print m+0}' || true)
    if [ "\${ploidy:-0}" -gt 2 ]; then
        echo "ERROR: genotypes with \$ploidy alleles in ${vcf}: only haploid and diploid samples are supported." >&2
        echo "Call the polyploid samples as diploid, or take them out of the VCF (bcftools view -s ^NAME)." >&2
        exit 1
    fi

    # 1. drop SNPs within ${params.snp_gap} bp of an indel, then keep biallelic SNPs only
    bcftools filter --threads \$t --SnpGap ${params.snp_gap} s0.bcf -Ou \\
        | bcftools view --threads \$t -m2 -M2 -v snps -Ob -o s1.bcf
    bcftools index s1.bcf
    log biallelic_snps s1.bcf "biallelic SNPs, >${params.snp_gap} bp from indels"

    # 2. site-quality filters (only for annotations present in the header)
    expr=()
    ${params.min_qual ? "expr+=(\"QUAL<${params.min_qual}\")" : ''}
    if [ "${params.gatk_hard_filters}" = "true" ]; then
        hdr INFO QD             && expr+=("INFO/QD<2.0")
        hdr INFO FS             && expr+=("INFO/FS>60.0")
        hdr INFO MQ             && expr+=("INFO/MQ<40.0")
        hdr INFO SOR            && expr+=("INFO/SOR>3.0")
        hdr INFO MQRankSum      && expr+=("INFO/MQRankSum<-12.5")
        hdr INFO ReadPosRankSum && expr+=("INFO/ReadPosRankSum<-8.0")
    fi
    if [ \${#expr[@]} -gt 0 ]; then
        e=\$(IFS='|'; echo "\${expr[*]}" | sed 's/|/ || /g')
        echo "site filter: \$e" >&2
        bcftools view --threads \$t -e "\$e" s1.bcf -Ob -o s2.bcf
    else
        cp s1.bcf s2.bcf
        e="none (no QUAL/GATK annotations found)"
    fi
    bcftools index -f s2.bcf
    log site_quality s2.bcf "exclude: \$e"

    # 3. excessive depth (paralogs / repeats): INFO/DP > ${params.max_depth_factor} x median
    if hdr INFO DP; then
        med=\$(bcftools query -f '%INFO/DP\\n' s2.bcf | awk '\$1!="."' | sort -n | awk '{a[NR]=\$1} END{if(NR==0){print 0}else{print a[int((NR+1)/2)]}}')
        maxdp=\$(awk -v m="\$med" -v f=${params.max_depth_factor} 'BEGIN{printf "%d", m*f}')
        if [ "\$maxdp" -gt 0 ]; then
            bcftools view --threads \$t -e "INFO/DP>\$maxdp" s2.bcf -Ob -o s3.bcf
            d="exclude INFO/DP > \$maxdp (median \$med x ${params.max_depth_factor})"
        else
            cp s2.bcf s3.bcf; d="skipped (median INFO/DP is 0)"
        fi
    else
        cp s2.bcf s3.bcf; d="skipped (no INFO/DP)"
    fi
    bcftools index -f s3.bcf
    log site_depth s3.bcf "\$d"

    # 4. genotype masking: set low-confidence genotypes to missing
    g=()
    hdr FORMAT DP && g+=("FMT/DP<${params.min_gt_depth}")
    hdr FORMAT GQ && g+=("FMT/GQ<${params.min_gq}")
    if [ \${#g[@]} -gt 0 ]; then
        # single '|' = per-sample OR (with '||' bcftools evaluates per site and masks every sample)
        ge=\$(IFS='|'; echo "\${g[*]}" | sed 's/|/ | /g')
        bcftools filter --threads \$t -S . -e "\$ge" s3.bcf -Ob -o s4.bcf
    else
        cp s3.bcf s4.bcf; ge="none (no FORMAT/DP or GQ)"
    fi
    bcftools index -f s4.bcf
    log genotype_mask s4.bcf "set GT missing where: \$ge"

    # 5. haploid organisms called as diploid: heterozygous calls are errors -> missing
    if [ "${haploid_mask}" = "true" ]; then
        bcftools +setGT s4.bcf -Ob -o s5.bcf -- -t q -n . -i 'GT="het"'
        hm="heterozygous genotypes set to missing (--ploidy haploid)"
    elif [ -s "${haploid ?: 'no_haploid_list'}" ]; then
        # haploid samples among diploid ones (e.g. haploid cultures, male bees): their heterozygous calls -> missing,
        # then one allele per genotype (0/0 -> 0), so each counts as one chromosome downstream
        bcftools query -l s4.bcf | sort > vcf_samples.txt
        awk 'NR == FNR {v[\$1]; next} \$1 in v' vcf_samples.txt ${haploid} | sort -u > hap_in_vcf.txt
        if [ -s hap_in_vcf.txt ]; then
            awk '{print \$1" H"}' hap_in_vcf.txt > hap_sex.txt
            printf '* * * H 1\\n' > hap_ploidy.txt
            bcftools +setGT s4.bcf -Ou -- -t q -n . -i 'GT[@hap_in_vcf.txt]="het"' \\
                | bcftools +fixploidy -Ob -o s5.bcf -- -s hap_sex.txt -p hap_ploidy.txt -d 2
            hm="\$(wc -l < hap_in_vcf.txt) haploid sample(s): heterozygous calls set to missing, genotypes made haploid (\$(paste -sd, hap_in_vcf.txt))"
        else
            cp s4.bcf s5.bcf; hm="none of the haploid samples is in the VCF"
        fi
    else
        cp s4.bcf s5.bcf; hm="not applied (--ploidy ${params.ploidy})"
    fi
    bcftools index -f s5.bcf
    log haploid_het_mask s5.bcf "\$hm"

    # 6. drop sites with no remaining variation, write output
    bcftools view --threads \$t --min-ac 1:minor s5.bcf -Oz -o ${prefix}.vcf.gz
    bcftools index --threads \$t ${prefix}.vcf.gz
    log polymorphic ${prefix}.vcf.gz "sites still polymorphic after masking"

    bcftools stats -s - ${prefix}.vcf.gz > ${prefix}.stats.txt
    rm -f s?.bcf s?.bcf.csi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version 2>&1 | head -n1 | sed 's/^.*bcftools //; s/ .*\$//')
END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}.sitefilt"
    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.csi ${prefix}.site_filter_summary.tsv ${prefix}.stats.txt
    echo '"${task.process}": {bcftools: stub}' > versions.yml
    """
}
