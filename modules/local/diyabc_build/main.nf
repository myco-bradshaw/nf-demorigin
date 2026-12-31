// DIYABC's simulator has no conda package or container: compile it once from its source, at a fixed commit.
// Nextflow downloads the two archives on the machine it runs on, so compute nodes need no internet.
process DIYABC_BUILD {
    label 'process_low'
    label 'demorigin_diyabc'
    // by content: a resumed run downloads the archives again, and a new build would rerun every simulation
    cache 'deep'

    conda "${moduleDir}/environment.yml"

    input:
    path source, stageAs: 'diyabc.tar.gz'
    path dcmt  , stageAs: 'dcmt.tar.gz'     // its random-number library, a git submodule
    val commit

    output:
    path "diyabc_simulator", emit: simulator
    path "versions.yml"    , emit: versions

    script:
    """
    build_diyabc.sh ${source} ${dcmt} diyabc_simulator ${task.cpus}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        diyabc: ${commit.take(7)}
END_VERSIONS
    """

    stub:
    """
    touch diyabc_simulator
    echo '"${task.process}": {diyabc: stub}' > versions.yml
    """
}
