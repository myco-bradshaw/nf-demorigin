process INTRODUCTIONS {
    tag "$meta.id"
    label 'process_medium'
    label 'demorigin_python'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(vcf)   // analysis VCF: every SNP, outgroup samples included
    path popmap
    path years                   // sample,year table or []: oldest collection year per lineage

    output:
    tuple val(meta), path("introductions_*"), emit: results
    tuple val(meta), path("introductions_lineage_popmap.txt"), path("introductions_lineage_sets.txt"), optional: true, emit: lineages
    path "versions.yml"                      , emit: versions

    script:
    def outgroup = params.outgroup_pop ? "--outgroup ${params.outgroup_pop}" : ''
    def yrs      = years ? "--years ${years}" : ''
    """
    export MPLBACKEND=Agg
    introductions.py \\
        --vcf ${vcf} --popmap ${popmap} ${outgroup} --ploidy ${params.ploidy} \\
        --block-bp ${params.bootstrap_block_bp} --bootstrap ${params.introductions_bootstrap} \\
        --seed ${params.seed} ${yrs} --lineage-min-samples ${params.lineage_min_samples} --out introductions

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        introductions: \$(introductions.py --version)
    \$(py_versions.py python numpy matplotlib)
    END_VERSIONS
    """

    stub:
    """
    touch introductions_regions.tsv introductions_clades.tsv introductions_sample_sources.tsv introductions_tree.nwk
    # one stub lineage set from the first two ingroup populations, so the dating step is exercised too
    cp ${popmap} introductions_lineage_popmap.txt
    awk -v og="${params.outgroup_pop ?: ''}" '!/^#/ && NF>=2 && \$2!=og && !(\$2 in s) {s[\$2]=1; p[++n]=\$2}
        END {if (n>=2) print p[1]","p[2]}' ${popmap} > introductions_lineage_sets.txt
    echo '{}' > introductions_summary.json
    echo '"${task.process}": {introductions: stub}' > versions.yml
    """
}
