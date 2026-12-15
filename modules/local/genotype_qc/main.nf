process GENOTYPE_QC {
    label 'process_low'
    label 'demorigin_python'

    conda "${moduleDir}/environment.yml"

    input:
    path vcf          // site-filtered VCF (before sample subsetting / thinning), with FORMAT/AD
    path popmap       // QC-cleaned popmap
    path callable     // callable_sites.json or []
    path mapping      // read_mapping_qc.tsv or []
    path years        // sample,year table or []
    path mixture, stageAs: 'earlier/*'   // mixture_qc_summary.json (MIXTURE_QC) or []: flags reused
    path haploid, stageAs: 'haploid/*'   // haploid sample names or [] (--skip_qc: the VCF still codes them as diploid)

    output:
    path "genotype_qc_samples.tsv"    , emit: samples
    path "genotype_qc_populations.tsv", emit: populations
    path "genotype_qc_summary.json"   , emit: json
    path "genotype_qc.png"            , emit: png, optional: true
    path "versions.yml"               , emit: versions

    script:
    def og = params.outgroup_pop ? "--outgroup ${params.outgroup_pop}" : ''
    """
    genotype_qc.py --vcf ${vcf} --popmap ${popmap} ${og} --ploidy ${params.ploidy} \\
        ${callable ? "--callable ${callable}" : ''} ${mapping ? "--mapping ${mapping}" : ''} \\
        ${years ? "--years ${years} --old-year ${params.old_sample_year}" : ''} \\
        --ab-min-depth ${params.ab_min_depth} --ab-max-excess ${params.ab_max_excess} \\
        ${callable ? "--pop-call-rate ${params.min_pop_call_rate ?: 0}" + (params.max_missing != null ? " --max-missing ${params.max_missing}" : '') : ''} \\
        ${mixture ? "--mixture-verdict ${mixture}" : ''} ${haploid ? "--haploid ${haploid}" : ''} \\
        --seed ${params.seed} --out genotype_qc

    printf '"%s":\\n    genotype_qc: %s\\n' '${task.process}' "\$(genotype_qc.py --version)" > versions.yml
    """

    stub:
    """
    printf 'sample\\tpopulation\\n' > genotype_qc_samples.tsv
    printf 'population\\n' > genotype_qc_populations.tsv
    echo '{"warnings": [], "mixed_samples": []}' > genotype_qc_summary.json
    echo '"${task.process}": {genotype_qc: stub}' > versions.yml
    """
}
