// Simulate one DIYABC run: the same number of data sets for every group of histories.
process DIYABC_SIMULATE {
    tag "$question $id"
    label 'process_medium'
    label 'process_long'
    label 'demorigin_diyabc'
    // by content: steps before this one may rerun (e.g. after setting --recombination_rate) and write the same files
    cache 'deep'
    // CPU count reaches the script through the environment, not the script text, so changing it reruns nothing
    beforeScript { "export DEMORIGIN_CPUS=${task.cpus}; if mkdir -p \"\$HOME/.demorigin_tmp\" 2>/dev/null; then DEMORIGIN_TMP=\$(mktemp -d \"\$HOME/.demorigin_tmp/XXXXXXXX\") && export TMPDIR=\"\$DEMORIGIN_TMP\"; fi" }

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(question), val(id), path(snps, stageAs: 'given/*'), path(header, stageAs: 'given/*'), path(info, stageAs: 'given/*')
    path simulator, stageAs: 'diyabc_simulator'

    output:
    tuple val(question), path("${id}"), emit: run
    path "versions.yml"               , emit: versions

    script:
    """
    # a copy: the simulator rewrites the settings file it is given
    mkdir ${id}
    cp ${snps} ${header} ${info} ${id}/
    diyabc_simulate.sh ./diyabc_simulator ${id} ${params.diyabc_simulations}
    # the forest reads three files; the rest is the simulator's own copies of the input
    rm -f ${id}/obs.snp* ${id}/RNG_state* ${id}/first_records*

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        diyabc_simulations: ${params.diyabc_simulations}
END_VERSIONS
    """

    stub:
    """
    mkdir ${id} && touch ${id}/reftableRF.bin
    echo '"${task.process}": {diyabc_simulations: stub}' > versions.yml
    """
}
