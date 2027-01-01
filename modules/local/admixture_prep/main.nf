process ADMIXTURE_PREP {
    tag "$meta.id"
    label 'process_low'
    label 'demorigin_tools'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(vcf)
    path popmap

    output:
    tuple val(meta), path("data.bed"), path("data.bim"), path("data.fam"), emit: plink
    path "versions.yml"                                                 , emit: versions

    script:
    """
    # ingroup samples only (outgroup excluded)
    awk -v og="${params.outgroup_pop ?: ''}" '!/^#/ && NF>=2 && \$2!=og {print \$1"\\t"\$1}' ${popmap} > keep.txt
    # haploid samples among diploid ones: their calls as homozygous diploid, which PLINK and ADMIXTURE expect
    # neutral contig names: PLINK reads numbers as human chromosomes, whatever the species: it drops
    # 24 as a Y and stops at 27
    bcftools query -f '%CHROM\\n' ${vcf} | uniq | awk '!seen[\$1]++ {print \$1"\\tctg"NR}' > contig_names.txt
    bcftools +fixploidy ${vcf} -Ou -- -f 2 | bcftools annotate --rename-chrs contig_names.txt -Oz -o diploid_coded.vcf.gz
    # --keep drops the outgroup first; sites called only there (or variable only against it) are then empty
    # or invariant among the ingroup samples. ADMIXTURE stops on a SNP with no genotypes ("all genotypes are
    # missing for a SNP locus"), and invariant SNPs carry no ancestry information: drop both.
    plink --vcf diploid_coded.vcf.gz --double-id --allow-extra-chr --set-missing-var-ids @:# \\
        --keep keep.txt --geno 0.999 --mac 1 --make-bed --out data --threads ${task.cpus}
    nsnp=\$(wc -l < data.bim)
    echo "ADMIXTURE input: \$(wc -l < data.fam) samples, \$nsnp SNPs" >&2
    if [ "\$nsnp" -lt 100 ]; then
        echo "ERROR: only \$nsnp SNPs left for ADMIXTURE after removing the outgroup and empty/invariant sites;" >&2
        echo "  use a smaller --thin_window for more SNPs, or --skip_structure" >&2
        exit 1
    fi
    # ADMIXTURE accepts only integer chromosome codes
    awk 'BEGIN{OFS="\\t"}{\$1=0; print}' data.bim > data.bim.tmp && mv data.bim.tmp data.bim

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        plink: \$(plink --version 2>&1 | head -n1 | sed 's/^PLINK v//; s/ .*\$//')
        bcftools: \$(bcftools --version 2>&1 | head -n1 | sed 's/^.*bcftools //; s/ .*\$//')
END_VERSIONS
    """

    stub:
    """
    touch data.bed data.bim
    awk -v og="${params.outgroup_pop ?: ''}" '!/^#/ && NF>=2 && \$2!=og {print \$1" "\$1" 0 0 0 -9"}' ${popmap} > data.fam
    echo '"${task.process}": {plink: stub}' > versions.yml
    """
}
