process EXPORT_RESULTS {
    label 'process_single'
    label 'demorigin_python'

    conda "${moduleDir}/environment.yml"

    input:
    path versions,   stageAs: 'versions/versions_???.yml'
    path run_info
    path qc_files,   stageAs: 'qc/*'
    path psi_files,  stageAs: 'origin/*'
    path div_files,  stageAs: 'origin/*'
    path summaries,  stageAs: 'gadma/*'
    path report_files, stageAs: 'report/*'
    path structure_files, stageAs: 'structure/*'
    path ci_files, stageAs: 'ci/*'
    path popmap, stageAs: 'popmap_qc.txt'

    output:
    path "demorigin_results.xlsx", emit: xlsx
    path "software_versions.yml" , emit: versions_yml
    path "software_versions.tsv" , emit: versions_tsv
    path "software_methods.md"   , emit: methods

    script:
    def summ = summaries ? '--summaries gadma/*.json' : ''
    """
    export_results.py \\
        --versions versions/*.yml \\
        --run-info ${run_info} \\
        --qc-dir qc --origin-dir origin --report-dir report \\
        --structure-dir structure --ci-dir ci --popmap popmap_qc.txt \\
        ${summ} \\
        --outdir .
    """

    stub:
    """
    touch demorigin_results.xlsx software_versions.yml software_versions.tsv software_methods.md
    """
}
