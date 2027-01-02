// One answer from all DIYABC runs: which claim the votes support, how sure that is, and which claims are ruled out.
process DIYABC_SUMMARY {
    tag "$question"
    label 'process_single'
    label 'demorigin_python'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(question), path(forests), path(plan)

    output:
    path "${name}_summary.json", emit: json
    path "${name}_*.tsv"       , emit: tsv
    path "${name}_summary.png" , emit: png
    path "versions.yml"        , emit: versions

    script:
    name = question == 'origin' ? 'diyabc_origin' : 'diyabc'
    """
    diyabc_summary.py --plan ${plan} --runs ${forests} --out ${name}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        diyabc_summary: \$(diyabc_summary.py --version)
    \$(py_versions.py python numpy matplotlib)
END_VERSIONS
    """

    stub:
    name = question == 'origin' ? 'diyabc_origin' : 'diyabc'
    """
    echo '{"findings": []}' > ${name}_summary.json
    touch ${name}_groups.tsv ${name}_histories.tsv ${name}_runs.tsv ${name}_summary.png
    echo '"${task.process}": {diyabc_summary: stub}' > versions.yml
    """
}
