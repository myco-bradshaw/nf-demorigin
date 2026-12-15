process ADMIXTURE {
    tag "$meta.id"
    label 'process_medium'
    label 'demorigin_tools'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(vcf)
    path popmap

    output:
    tuple val(meta), path("admixture/*"), emit: results
    path "versions.yml"                 , emit: versions

    script:
    def kmax = params.admixture_kmax
    """
    mkdir -p admixture
    # ingroup samples only (outgroup excluded)
    awk -v og="${params.outgroup_pop ?: ''}" '!/^#/ && NF>=2 && \$2!=og {print \$1"\\t"\$1}' ${popmap} > keep.txt
    # haploid samples among diploid ones: their calls as homozygous diploid, which PLINK and ADMIXTURE expect
    bcftools +fixploidy ${vcf} -Oz -o diploid_coded.vcf.gz -- -f 2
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
    printf "K\\tcv_error\\n" > admixture/cv_errors.tsv
    for K in \$(seq 1 ${kmax}); do
        if ! admixture --cv=${params.admixture_cv} -s ${params.seed} -j${task.cpus} data.bed \$K > admixture/K\$K.log 2>&1; then
            echo "ERROR: ADMIXTURE failed at K=\$K; the end of its log:" >&2
            tail -n 5 admixture/K\$K.log >&2
            exit 1
        fi
        cv=\$(grep -o "CV error (K=\$K): [0-9.]*" admixture/K\$K.log | awk '{print \$NF}')
        printf "%s\\t%s\\n" "\$K" "\$cv" >> admixture/cv_errors.tsv
        mv data.\$K.Q admixture/K\$K.Q
        rm -f data.\$K.P
    done
    cut -d' ' -f1 data.fam > admixture/samples.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        plink: \$(plink --version 2>&1 | head -n1 | sed 's/^PLINK v//; s/ .*\$//')
        bcftools: \$(bcftools --version 2>&1 | head -n1 | sed 's/^.*bcftools //; s/ .*\$//')
        admixture: \$(admixture --version 2>&1 | grep -o 'Version [0-9.]*' | head -n1 | sed 's/Version //')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p admixture && printf "K\\tcv_error\\n1\\t0.3\\n" > admixture/cv_errors.tsv
    echo '"${task.process}": {admixture: stub}' > versions.yml
    """
}
