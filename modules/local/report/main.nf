process REPORT {
    label 'process_single'
    label 'demorigin_python'

    conda "${moduleDir}/environment.yml"

    input:
    path summaries, stageAs: 'gadma/*'
    path model_pngs
    path psi_files
    path div_files
    path qc_files, stageAs: 'qc/*'
    path structure_files, stageAs: 'structure/*'
    path ci_files, stageAs: 'ci/*'
    path popmap, stageAs: 'popmap_qc.txt'
    path coords
    val  full_fits   // number of GADMA fits the full (non-pilot) run would make
    path lineage_files, stageAs: 'lineage/*'   // LINEAGE_DATING summaries and CIs, or []
    path map_data, stageAs: 'natural_earth'   // Natural Earth shapefiles (assets/natural_earth)
    path refinement, stageAs: 'population_refinement_in.tsv'   // population refinement samples table (--refine_populations), or []
    path temporal, stageAs: 'temporal_signal_in.json'          // TEMPORAL_SIGNAL result, or []
    path tree_files, stageAs: 'tree/*'   // TREE_CHECK results, or []
    path haplotype_files, stageAs: 'haplotype/*'   // HAPLOTYPE_CHECKS results, or []
    path diyabc_files, stageAs: 'diyabc/*'         // DIYABC_INFERENCE results, or []

    output:
    path "demorigin_report.html", emit: html
    path "*.tsv"                , emit: tables
    path "summary_verdicts.txt" , emit: verdicts
    path "figures/*"            , emit: figures
    path "versions.yml"         , emit: versions

    script:
    def summ = summaries ? "--summaries gadma/*.json" : ''
    def psi  = psi_files ? '--psi-prefix psi' : ''
    def div  = div_files ? '--div-prefix diversity' : ''
    def qc   = qc_files ? '--qc-dir qc' : ''
    def st   = structure_files ? '--structure-dir structure' : ''
    def ci   = ci_files ? '--ci-dir ci' : ''
    def lin  = lineage_files ? '--lineage-dir lineage' : ''
    def tree = tree_files ? '--tree-dir tree' : ''
    def hap  = haplotype_files ? '--haplotype-dir haplotype' : ''
    def diy  = diyabc_files ? '--diyabc-dir diyabc' : ''
    def refi = refinement ? '--population-refinement population_refinement_in.tsv' : ''
    // the full run's parallelism, for the pilot's projection: on one machine (local executor) its CPUs; on a
    // cluster every fit is its own job (0: the report gives per-job wall time)
    def run_cpus = task.executor == 'local' ? Runtime.runtime.availableProcessors() : 0
    def pilot = params.pilot ? "--pilot --pilot-full-fits ${full_fits} --max-cpus ${run_cpus} --stuck-generations ${params.gadma_stuck_generations ?: 100}" : ''
    // the rate GADMA used: --mutation_rate, else the default (published Agaricomycete estimate), with its range
    def mu_eff   = params.mutation_rate ?: params.mutation_rate_default
    def mu_range = params.mutation_rate_range ?: (params.mutation_rate ? null : params.mutation_rate_default_range)
    def tsig = temporal ? '--temporal-signal temporal_signal_in.json' : ''
    def dating = [mu_eff ? "--mutation-rate ${mu_eff}" : '',
                  mu_eff ? "--mutation-rate-source ${params.mutation_rate ? 'given' : 'default'}" : '',
                  mu_range ? "--mutation-rate-range '${mu_range}'" : '',
                  "--dating-rate ${params.dating_rate}", tsig,
                  params.generation_time ? "--generation-time ${params.generation_time}" : '',
                  params.generation_time_range ? "--generation-time-range '${params.generation_time_range}'" : '',
                  params.sampling_year ? "--sampling-year ${params.sampling_year}" : '',
                  params.dating_threshold_year ? "--threshold-year ${params.dating_threshold_year}" : ''].findAll { it }.join(' ')
    def label = (params.transversions_only ? 'SNP set: transversions only (damage-robust)' : 'SNP set: all SNPs') +
                (params.origin_pops ? " | origin search over: ${params.origin_pops}" : '')
    """
    export MPLBACKEND=Agg
    make_report.py ${summ} ${psi} ${div} ${qc} ${st} ${ci} ${lin} ${tree} ${hap} ${diy} --popmap popmap_qc.txt --run-label "${label}" --coords ${coords} --map-data natural_earth ${pilot} ${dating} ${refi} --min-repeats-agree ${params.min_repeats_agree} --outdir .
    mkdir -p figures
    touch summary_verdicts.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        make_report: \$(make_report.py --version)
    \$(py_versions.py python numpy matplotlib cartopy)
END_VERSIONS
    """

    stub:
    """
    mkdir -p figures && touch demorigin_report.html topology_ranking.tsv figures/stub.png summary_verdicts.txt
    echo "summaries: ${summaries}" > stub_inputs.tsv
    echo "psi: ${psi_files} div: ${div_files}" >> stub_inputs.tsv
    echo "trees: ${tree_files}" >> stub_inputs.tsv
    echo "haplotype: ${haplotype_files} diyabc: ${diyabc_files}" >> stub_inputs.tsv
    echo '"${task.process}": {make_report: stub}' > versions.yml
    """
}
