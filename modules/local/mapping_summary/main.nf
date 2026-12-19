process MAPPING_SUMMARY {
    label 'process_single'
    label 'demorigin_python'

    conda "${moduleDir}/environment.yml"

    input:
    path jsons

    output:
    path "read_mapping_qc.tsv"  , emit: tsv
    path "mapping_summary.json" , emit: json
    path "mapping_*.png"        , emit: png, optional: true
    path "versions.yml"         , emit: versions

    script:
    """
    mapping_summary.py ${jsons} \\
        --min-mapping-rate ${params.min_mapping_rate} --min-depth ${params.min_mean_depth} \\
        --min-gt-depth ${params.min_gt_depth} --damage-mask-bp ${params.damage_mask_bp == null ? 'auto' : params.damage_mask_bp}

    printf '"%s":\\n    mapping_summary: %s\\n' '${task.process}' "\$(mapping_summary.py --version)" > versions.yml
    """

    stub:
    """
    printf 'sample\\tpopulation\\n' > read_mapping_qc.tsv
    echo '{"n_samples": 0, "warnings": []}' > mapping_summary.json
    echo '"${task.process}": {mapping_summary: stub}' > versions.yml
    """
}
