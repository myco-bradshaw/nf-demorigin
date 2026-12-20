process ADMIXTURE_GATHER {
    tag "$meta.id"
    label 'process_single'
    label 'demorigin_tools'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(qs, stageAs: 'runs/*'), path(logs, stageAs: 'runs/*'), path(fam)

    output:
    tuple val(meta), path("admixture/*"), emit: results
    path "versions.yml"                 , emit: versions

    script:
    // one ADMIXTURE run per K (nf-core module): the ancestry fractions and logs of K = 1..--admixture_kmax,
    // and the cross-validation error of each, in the layout the report reads
    """
    mkdir -p admixture
    printf "K\\tcv_error\\n" > admixture/cv_errors.tsv
    for K in \$(seq 1 ${params.admixture_kmax}); do
        [ -f runs/data.\$K.log ] || { echo "ERROR: no ADMIXTURE run for K=\$K" >&2; exit 1; }
        cv=\$(grep -o "CV error (K=\$K): [0-9.]*" runs/data.\$K.log | awk '{print \$NF}' || true)
        printf "%s\\t%s\\n" "\$K" "\$cv" >> admixture/cv_errors.tsv
        cp runs/data.\$K.Q admixture/K\$K.Q
        cp runs/data.\$K.log admixture/K\$K.log
    done
    cut -d' ' -f1 ${fam} > admixture/samples.txt

    printf '"%s":\\n    coreutils: %s\\n' '${task.process}' "\$(cp --version | head -n1 | sed 's/.* //')" > versions.yml
    """

    stub:
    """
    mkdir -p admixture && printf "K\\tcv_error\\n1\\t0.3\\n" > admixture/cv_errors.tsv
    echo '"${task.process}": {coreutils: stub}' > versions.yml
    """
}
