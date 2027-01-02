// The histories DIYABC compares and one SNP file per run: main, and one for each check that applies (without old
// specimens, without damage-type SNPs, without specimens the haplotype checks flag as mixed, without chosen samples).
process DIYABC_PREPARE {
    tag "$question"
    label 'process_single'
    label 'demorigin_python'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(question), val(meta), path(vcf)     // route or origin; every filtered SNP (not LD-thinned)
    path popmap
    path regions, stageAs: 'regions/*'     // the original regions' popmap (used if popmap lacks a named population), or []
    path years                      // collection years, or []
    path checks                     // haplotype_checks.json, or []
    path scenarios, stageAs: 'given_scenarios.txt'     // --diyabc_scenarios, or []

    output:
    tuple val(question), path("runs/*")   , emit: runs
    tuple val(question), path("plan.json"), emit: plan
    path "scenarios*.txt"                 , emit: scenarios
    path "versions.yml"                   , emit: versions

    script:
    def histories = scenarios ? "--scenarios given_scenarios.txt"
        : "--question ${question} --source ${params.diyabc_source} --regions ${params.diyabc_regions.toString().replaceAll(/\s/, '')}" +
          (params.diyabc_second_arrival ? " --second-arrival ${params.diyabc_second_arrival}" : '')
    def opt = [ regions ? "--region-popmap ${regions}" : '',
                years ? "--sample-years ${years} --old-sample-year ${params.old_sample_year}" : '',
                checks ? "--haplotype-checks ${checks}" : '',
                params.diyabc_drop_samples ? "--drop '${params.diyabc_drop_samples}'" : '',
                params.transversions_only ? '--transversions-only' : '',
                params.diyabc_sensitivity ? '' : '--main-only' ].findAll { it }.join(' ')
    """
    diyabc_prepare.py --vcf ${vcf} --popmap ${popmap} --ploidy ${params.ploidy} ${histories} ${opt} \\
        --max-snps ${params.diyabc_max_snps} --min-distance ${params.diyabc_min_distance} --min-maf ${params.diyabc_min_maf} \\
        --seed ${params.seed} --out .

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        diyabc_prepare: \$(diyabc_prepare.py --version)
    \$(py_versions.py python)
END_VERSIONS
    """

    stub:
    def name = question == 'origin' ? 'scenarios_origin.txt' : 'scenarios.txt'
    """
    mkdir -p runs/main runs/no_damage_type_snps
    touch runs/{main,no_damage_type_snps}/{obs.snp,headerRF.txt,run.json} plan.json ${name}
    echo '"${task.process}": {diyabc_prepare: stub}' > versions.yml
    """
}
