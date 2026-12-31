// One answer from all DIYABC runs: which claim the votes support, how sure that is, and which claims are ruled out.
process DIYABC_SUMMARY {
    label 'process_single'
    label 'demorigin_python'

    conda "${moduleDir}/environment.yml"

    input:
    path forests
    path plan

    output:
    path "diyabc_summary.json", emit: json
    path "diyabc_*.tsv"       , emit: tsv
    path "diyabc_summary.png" , emit: png
    path "versions.yml"       , emit: versions

    script:
    """
    diyabc_summary.py --plan ${plan} --runs ${forests} --out diyabc

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        diyabc_summary: \$(diyabc_summary.py --version)
    \$(py_versions.py python numpy matplotlib)
END_VERSIONS
    """

    stub:
    """
    echo '{"findings": []}' > diyabc_summary.json
    touch diyabc_groups.tsv diyabc_histories.tsv diyabc_runs.tsv diyabc_summary.png
    echo '"${task.process}": {diyabc_summary: stub}' > versions.yml
    """
}
