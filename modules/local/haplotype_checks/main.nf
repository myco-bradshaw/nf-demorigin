// Recent crashes and founding events, read from long identical stretches of genome within and between specimens, and
// how fast linkage fades with distance. Needs no demographic model, so it checks whichever model is fitted.
process HAPLOTYPE_CHECKS {
    label 'process_single'
    label 'demorigin_python'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(vcf)      // every filtered SNP (not LD-thinned)
    path popmap

    output:
    path "haplotype_checks.json", emit: json
    path "haplotype_*.tsv"      , emit: tsv
    path "haplotype_checks.png" , emit: png, optional: true
    path "versions.yml"         , emit: versions

    script:
    def opt = [ params.outgroup_pop ? "--outgroup ${params.outgroup_pop}" : '',
                params.mutation_rate ? "--mutation-rate ${params.mutation_rate}" : '',
                params.recombination_rate ? "--recombination-rate ${params.recombination_rate}" : '',
                params.haplotype_length ? "--length ${params.haplotype_length}" : '' ].findAll { it }.join(' ')
    """
    haplotype_checks.py --vcf ${vcf} --popmap ${popmap} --ploidy ${params.ploidy} ${opt} --seed ${params.seed} --out haplotype

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        haplotype_checks: \$(haplotype_checks.py --version)
    \$(py_versions.py python numpy scipy)
END_VERSIONS
    """

    stub:
    """
    echo '{"flagged": {}, "findings": []}' > haplotype_checks.json
    touch haplotype_specimens.tsv haplotype_population_pairs.tsv haplotype_specimen_pairs.tsv haplotype_linkage.tsv haplotype_checks.png
    echo '"${task.process}": {haplotype_checks: stub}' > versions.yml
    """
}
