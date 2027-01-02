// Inside the container, TMPDIR must name the task's own folder (under $HOME/.demorigin_tmp), and be writable.
// .github/workflows/singularity.yml runs it with the pipeline's settings: nextflow run tests/container_tmp.nf -c nextflow.config
process TEMPORARY_FOLDER {
    label 'demorigin_python'

    output:
    stdout

    script:
    """
    case "\$TMPDIR" in */.demorigin_tmp/*) ;; *) echo "TMPDIR is '\$TMPDIR'" >&2; exit 1 ;; esac
    touch "\$TMPDIR/written"
    [ "\$(python3 -c 'import tempfile; print(tempfile.gettempdir())')" = "\$TMPDIR" ] || { echo "Python uses another folder" >&2; exit 1; }
    echo "temporary folder: \$TMPDIR"
    """
}

workflow {
    TEMPORARY_FOLDER().view()
}
