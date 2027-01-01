process REFINE_POPULATIONS {
    tag "${source}"
    label 'process_single'
    label 'demorigin_python'

    conda "${moduleDir}/environment.yml"

    input:
    path run_files, stageAs: 'run/*'   // introductions_regions.tsv, introductions_lineages.tsv, sample_qc.tsv
    path popmap                        // this run's popmap (sample<TAB>population)
    path pop_coords                    // population,latitude,longitude or []
    path sample_coords                 // sample,latitude,longitude or []: new lineages placed at their samples
    val source                         // 'this run' or the previous run's folder, for the .md

    output:
    path "refined_samples.tsv"    , emit: samples
    path "refined_pop_coords.csv" , emit: pop_coords
    path "refined_populations.tsv", emit: populations
    path "refined_popmap.txt"     , emit: popmap
    path "refined.md"             , emit: md
    path "versions.yml"           , emit: versions

    script:
    def outgroup = params.outgroup_pop ? "--outgroup ${params.outgroup_pop}" : ''
    def pcoords  = pop_coords ? "--pop-coords ${pop_coords}" : ''
    def scoords  = sample_coords ? "--sample-coords ${sample_coords}" : ''
    def relatives = params.remove_relatives ? '' : '--no-remove-relatives'
    def drop     = params.refine_drop_regions ? "--drop-regions '${params.refine_drop_regions}'" : ''
    def keep     = params.refine_keep_regions ? "--keep-regions '${params.refine_keep_regions}'" : ''
    """
    refine_populations.py \\
        --results run --popmap ${popmap} ${pcoords} ${scoords} ${outgroup} \\
        --source "${source}" --split-evidence ${params.refine_split_evidence} --min-samples ${params.refine_min_samples} \\
        ${relatives} ${drop} ${keep} --out refined

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        refine_populations: \$(refine_populations.py --version)
    \$(py_versions.py python)
END_VERSIONS
    """

    stub:
    // no populations change: every sample keeps its population
    """
    printf 'sample\\toriginal_population\\tnew_population\\taction\\treason\\n' > refined_samples.tsv
    awk '!/^#/ && NF>=2 {print \$1"\\t"\$2"\\t"\$2"\\tkept\\tstub"}' ${popmap} >> refined_samples.tsv
    cp ${pop_coords ?: '/dev/null'} refined_pop_coords.csv
    grep -v '^#' ${popmap} > refined_popmap.txt || true
    printf 'population\\tregion\\n' > refined_populations.tsv
    echo '# Population refinement (stub)' > refined.md
    echo '"${task.process}": {refine_populations: stub}' > versions.yml
    """
}
