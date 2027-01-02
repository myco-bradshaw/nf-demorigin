process BCFTOOLS_FILTER {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/bcftools:1.20--h8b25389_0' :
        'biocontainers/bcftools:1.20--h8b25389_0' }"

    input:
    tuple val(meta), path(vcf), path(keep_samples)   // keep_samples: [] to keep all
    path popmap                                      // (cleaned) popmap, for per-population call rates
    path haploid                                     // haploid samples to make haploid here (--skip_qc route; [] = none)

    output:
    tuple val(meta), path("${prefix}.vcf.gz"), path("${prefix}.vcf.gz.csi"), emit: vcf_index
    tuple val(meta), path("${prefix}.vcf.gz")                               , emit: vcf
    tuple val(meta), path("${prefix}.thinned.vcf.gz")                       , emit: thinned
    path "${prefix}.filter_log.tsv"                                         , emit: log
    path "versions.yml"                                                     , emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}.filtered"
    def pop_rate    = params.min_pop_call_rate != null ? params.min_pop_call_rate : 0
    def max_missing = params.max_missing != null ? "-i 'F_MISSING<=${params.max_missing}'" : ''
    def min_qual    = params.min_qual ? "-e 'QUAL<${params.min_qual}'" : ''
    def do_thin     = params.thin_window && !(params.thin_window.toString().toLowerCase() in ['null', 'none', 'false', '0'])
    def thin        = do_thin ? "| bcftools +prune -n 1 -N 1st -w ${params.thin_window} -Ob -o step4.bcf" : "| bcftools view -Ob -o step4.bcf"
    // the thinned set feeds the analyses that assume unlinked SNPs (ADMIXTURE, PCA, TreeMix, clonality);
    // the SFS, GADMA, psi and diversity use every SNP (their block bootstraps / CLAIC handle linkage)
    // unless --thin_all
    def thin_all    = params.thin_all as boolean
    def args        = task.ext.args ?: ''
    // transitions (C<->T, A<->G) carry postmortem deamination damage in museum DNA
    def tv_expr     = '(REF="C" && ALT="T") || (REF="T" && ALT="C") || (REF="G" && ALT="A") || (REF="A" && ALT="G")'
    def tv_only     = params.transversions_only ? "-e '${tv_expr}'" : ''
    def subset      = keep_samples ? "-S ${keep_samples} --force-samples" : ''
    def og          = params.outgroup_pop ?: ''
    """
    # the statistics read one or two alleles per genotype
    ploidy=\$(bcftools query -f '[%GT\\n]' ${vcf} 2> /dev/null | head -n 200000 | awk '{n=split(\$1, a, /[\\/|]/); if (n > m) m = n} END {print m+0}' || true)
    if [ "\${ploidy:-0}" -gt 2 ]; then
        echo "ERROR: genotypes with \$ploidy alleles in ${vcf}: only haploid and diploid samples are supported." >&2
        echo "Call the polyploid samples as diploid, or take them out of the VCF (bcftools view -s ^NAME)." >&2
        exit 1
    fi

    # 1. subset to QC-passing samples (AC/AN recomputed), drop sites no longer polymorphic
    bcftools view --threads ${task.cpus} ${subset} -m2 -M2 -v snps ${args} ${vcf} -Ou \\
        | bcftools view --min-ac 1:minor -Ob -o step0.bcf
    # haploid samples among diploid ones (--skip_qc; otherwise VCF_SITE_FILTER did this): hets -> missing, one allele
    if [ -s "${haploid ?: 'no_haploid_list'}" ]; then
        bcftools query -l step0.bcf | sort > s0_samples.txt
        awk 'NR == FNR {v[\$1]; next} \$1 in v' s0_samples.txt ${haploid} | sort -u > hap_in_vcf.txt
        if [ -s hap_in_vcf.txt ]; then
            awk '{print \$1" H"}' hap_in_vcf.txt > hap_sex.txt
            printf '* * * H 1\\n' > hap_ploidy.txt
            bcftools +setGT step0.bcf -Ou -- -t q -n . -i 'GT[@hap_in_vcf.txt]="het"' \\
                | bcftools +fixploidy -Ou -- -s hap_sex.txt -p hap_ploidy.txt -d 2 \\
                | bcftools view --min-ac 1:minor -Ob -o step0h.bcf
            mv step0h.bcf step0.bcf
        fi
    fi
    bcftools view ${tv_only} step0.bcf -Ob -o step1.bcf
    bcftools index step1.bcf
    n_pre_tv=\$(bcftools view -H step0.bcf | wc -l); n_post_tv=\$(bcftools view -H step1.bcf | wc -l)

    # 2. per-population call rate: every ingroup population must have >= ${pop_rate} of its samples
    #    genotyped at a site. Old / low-coverage specimens then cost sites only in their own population.
    bcftools query -l step1.bcf | sort > vcf_samples.txt
    awk -v og="${og}" '!/^#/ && NF>=2 && \$2!=og {print \$1"\\t"\$2}' ${popmap} | sort -k1,1 > popmap_sorted.txt
    awk 'NR == FNR {v[\$1]; next} \$1 in v' vcf_samples.txt popmap_sorted.txt > pop_of_sample.txt
    if [ "${pop_rate}" != "0" ] && [ ! -s pop_of_sample.txt ]; then
        echo "ERROR: no sample of ${vcf} is in an ingroup population of ${popmap}: the call rate per population cannot be checked." >&2
        exit 1
    fi
    # safe group ids: population names may contain characters bcftools expressions cannot parse
    cut -f2 pop_of_sample.txt | sort -u | awk '{print \$1"\\tg"NR}' > group_ids.txt
    awk 'NR==FNR{id[\$1]=\$2; next}{print \$1"\\t"id[\$2]}' group_ids.txt pop_of_sample.txt > groups.txt
    # samples genotyped per population (NS), not called chromosomes, so haploid and diploid samples count alike
    expr=\$(awk -v r=${pop_rate} '{n[\$2]++} END{for(g in n){k=int(r*n[g]+0.999999); if(k<1)k=1; printf "%sINFO/NS_%s>=%d", (c++?" && ":""), g, k}}' groups.txt)
    if [ "${pop_rate}" != "0" ] && [ -s groups.txt ]; then
        drop=\$(cut -f2 group_ids.txt | sed 's|^|INFO/NS_|' | paste -sd, -)
        bcftools +fill-tags step1.bcf -Ou -- -S groups.txt -t NS \\
            | bcftools view -i "\$expr" -Ou \\
            | bcftools annotate -x "\$drop" -Ob -o step2.bcf
    else
        cp step1.bcf step2.bcf
        expr="none"
    fi
    {
        printf "rule\\tvalue\\n"
        printf "per_population_call_rate\\t%s\\n" "${pop_rate}"
        printf "call_rate_counts\\t%s\\n" "samples genotyped per population (haploid and diploid samples count alike)"
        printf "haploid_samples_made_here\\t%s\\n" "\$( [ -s hap_in_vcf.txt ] && paste -sd, hap_in_vcf.txt || echo none)"
        printf "expression\\t%s\\n" "\$expr"
        awk '{print "group_"\$2"\\t"\$1}' group_ids.txt
        printf "sites_before\\t%s\\n" "\$(bcftools view -H step1.bcf | wc -l)"
        printf "sites_after\\t%s\\n" "\$(bcftools view -H step2.bcf | wc -l)"
    } > ${prefix}.filter_log.tsv

    # 3. optional global missingness, QUAL, LD thinning
    bcftools view step2.bcf -Ou \\
        | bcftools view ${max_missing} -Ou \\
        | bcftools view ${min_qual} -Ob -o step3.bcf
    bcftools view step3.bcf -Ou ${thin}
    n_pre_thin=\$(bcftools view -H step3.bcf | wc -l); n_post_thin=\$(bcftools view -H step4.bcf | wc -l)

    # Thinning and transversions-only drop SNPs but not invariant sites, so the SFS then stands for a
    # smaller share of the callable genome. The share travels in the header; BUILD_SFS reads it and the
    # GADMA module scales the absolute-units sequence length with it.
    sub_tv=\$(awk -v a=\$n_pre_tv -v b=\$n_post_tv 'BEGIN{f=1; if(a>0) f*=b/a; printf "%.6g", f}')
    sub_thin=\$(awk -v a=\$n_pre_tv -v b=\$n_post_tv -v c=\$n_pre_thin -v d=\$n_post_thin \\
        'BEGIN{f=1; if(a>0) f*=b/a; if(c>0) f*=d/c; printf "%.6g", f}')
    echo "##demorigin_snp_subsample=\$sub_thin" > thin_header.txt
    bcftools annotate -h thin_header.txt step4.bcf -Oz -o ${prefix}.thinned.vcf.gz
    if [ "${thin_all ? 'yes' : 'no'}" = "yes" ]; then
        sub=\$sub_thin; cp ${prefix}.thinned.vcf.gz ${prefix}.vcf.gz
    else
        sub=\$sub_tv
        echo "##demorigin_snp_subsample=\$sub" > subsample_header.txt
        bcftools annotate -h subsample_header.txt step3.bcf -Oz -o ${prefix}.vcf.gz
    fi
    printf "snp_subsample\t%s\nsnp_subsample_thinned_set\t%s\nsnps_before_transversion_filter\t%s\nsnps_after_transversion_filter\t%s\nsnps_before_thinning\t%s\nsnps_after_thinning\t%s\nanalysis_vcf\t%s\n" \\
        "\$sub" "\$sub_thin" "\$n_pre_tv" "\$n_post_tv" "\$n_pre_thin" "\$n_post_thin" "${thin_all ? 'thinned (--thin_all)' : 'all SNPs (thinned set only for structure/clonality)'}" >> ${prefix}.filter_log.tsv
    bcftools index --threads ${task.cpus} ${prefix}.vcf.gz
    rm -f step0.bcf step1.bcf step1.bcf.csi step2.bcf step3.bcf step4.bcf

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version 2>&1 | head -n1 | sed 's/^.*bcftools //; s/ .*\$//')
END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}.filtered"
    """
    echo "" | gzip > ${prefix}.vcf.gz
    echo "" | gzip > ${prefix}.thinned.vcf.gz
    touch ${prefix}.vcf.gz.csi ${prefix}.filter_log.tsv
    echo '"${task.process}": {bcftools: 1.20}' > versions.yml
    """
}
