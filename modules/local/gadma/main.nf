process GADMA {
    tag "$meta.id"
    label 'process_high'
    label 'process_long'
    label 'demorigin_gadma'
    // CPU count reaches the script through the environment, not the script text, so changing
    // the CPU limit does not change the task hash (beforeScript is not hashed)
    beforeScript { "export DEMORIGIN_CPUS=${task.cpus}; if mkdir -p \"\$HOME/.demorigin_tmp\" 2>/dev/null; then DEMORIGIN_TMP=\$(mktemp -d \"\$HOME/.demorigin_tmp/XXXXXXXX\") && export TMPDIR=\"\$DEMORIGIN_TMP\"; fi" }

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(fs), path(sfs_json), path(boot_dir)
    path callable    // callable_sites.json from the GVCFs (--input route), or [] -> --callable_length

    output:
    tuple val(meta), path("${meta.id}_gadma"), emit: results
    tuple val(meta), path("${meta.id}.params"), emit: params
    // the exported models alone (content-stable; GADMA_CI is cached on these, not on the whole directory)
    // (with the moments model code, which says whether the fit has an ancestral-misidentification parameter)
    tuple val(meta), path("${meta.id}_gadma/{*demes_code*.yml,best_*_model_moments_code.py}"), optional: true, emit: models
    path "versions.yml"                       , emit: versions

    script:
    def k        = meta.pops.size()
    def init     = params.initial_structure ?: (['1'] * k).join(',')
    // cap on repeats across batches; 0 = three batches (with the default 10 repeats: 30, the cap before 1.26)
    def max_repeats = (params.gadma_max_repeats as int) > 0 ? (params.gadma_max_repeats as int) : 3 * (params.gadma_repeats as int)
    def fin      = meta.final_structure ?: params.final_structure ?: ((['2'] + ['1'] * (k - 1)).take(k)).join(',')
    // initial structure must not exceed the final one in any period
    if (init.split(',').size() != k || [init.split(','), fin.split(',')].transpose().any { a, b -> (a as int) > (b as int) })
        init = (['1'] * k).join(',')
    def nomig    = meta.containsKey('no_migrations') ? meta.no_migrations : params.no_migrations
    // a name that YAML reads as a number, a date or true/false (1, 2020-01-01, No) is quoted, or GADMA does not find it
    def yaml_word = /(?i)y|n|yes|no|on|off|true|false|null|0x[0-9a-f]+|[0-9][0-9._]*(e[+-]?[0-9]+)?|[0-9]{4}-[0-9]{1,2}-[0-9]{1,2}/
    def labels   = meta.pops.collect { it ==~ yaml_word ? '"' + it + '"' : it }
    def lines    = [
        "Output directory: ${meta.id}_gadma",
        "Input data: ${fs}",
        "Population labels: [${labels.join(', ')}]",
        "Engine: ${params.engine}",
        "Initial structure: [${init}]",
        "Final structure: [${fin}]",
        "Only sudden: ${params.only_sudden ? 'True' : 'False'}",
        "No migrations: ${nomig ? 'True' : 'False'}",
        "Symmetric migrations: ${params.symmetric_migrations ? 'True' : 'False'}",
        // free daughter sizes: the exported demes graph then has exactly GADMA's parameters,
        // which GADMA_CI perturbs (split fractions would add a sum constraint the graph does not carry)
        "Split fractions: False",
        "Local optimizer: ${params.local_optimizer}",
        "Model plot engine: demes",
        "Number of repeats: ${params.gadma_repeats}",
        "Silence: True",
    ]
    // The SFS is built from every SNP (linked) unless --thin_all puts the LD-thinned set into it: only then
    // can GADMA treat the SNPs as unlinked (AIC); otherwise CLAIC with the bootstrap spectra
    def thinning = params.thin_window && !(params.thin_window.toString().toLowerCase() in ['null', 'none', 'false', '0'])
    // (CLAIC needs the bootstrap spectra: without them GADMA can only use AIC, so it is told the SNPs are unlinked)
    def linked = params.linked_snps != null ? params.linked_snps : (!(thinning && params.thin_all) && params.n_bootstrap >= 2)
    lines << "Linked SNP's: ${linked ? 'True' : 'False'}"
    // linked SNPs -> CLAIC needs bootstrapped spectra (built by BUILD_SFS)
    if (linked && params.n_bootstrap >= 2) lines << "Directory with bootstrap: ${boot_dir}"
    // a single outgroup mislabels some ancestral states; GADMA can estimate that rate
    if (params.ancestral != 'none' && params.ancestral_misid) lines << "Ancestral state misid error: True"
    // Units. GADMA 2.0.x writes the demes graph only when Mutation rate and Sequence length are both set.
    // Each spectrum keeps a different fraction of the genome (polarisation + this set's projection filter;
    // BUILD_SFS writes it as site_fraction), so its effective length is L_genome x site_fraction. Using that per-fit length
    // puts every population set on one time scale:
    //   absolute : --mutation_rate + --callable_length (genome-wide callable bp) -> generations
    //   relative : no mutation rate -> mu*L_genome fixed at 1; times comparable across sets, not absolute
    //   fixed    : --mutation_rate + --sequence_length (same L for every set; legacy, not comparable)
    //   With --input and no length given, the genome-wide callable length comes from the GVCFs (CALLABLE_SITES).
    //   Absolute units also scale L by the SFS's snp_subsample: thinning / transversions-only drop SNPs but no
    //   invariant sites, so the spectrum stands for that much less of the callable genome.
    //   The rate sets only the time scale of the fit: the report re-dates with the rate range or the temporal signal.
    def auto_L = params.input && !params.callable_length && !params.sequence_length
    def mu_eff = params.mutation_rate
    def units_mode = (mu_eff && (params.callable_length || auto_L)) ? 'absolute' :
                     (mu_eff && params.sequence_length) ? 'fixed' : 'relative'
    def mu    = units_mode == 'relative' ? '1e-08' : mu_eff
    def lgen  = units_mode == 'absolute' ? params.callable_length : 100000000
    if (params.generation_time) {
        lines << "Time for generation: ${params.generation_time}"
        lines << "Units of time in drawing: ${params.time_units_drawing}"
    } else {
        lines << "Units of time in drawing: generations"
    }
    // stopping rules (GADMA defaults when unset): a GA run per structure stage stops after
    // 'Stuck generation number' generations without improvement, or at the iteration caps
    if (params.gadma_stuck_generations) lines << "Stuck generation number: ${params.gadma_stuck_generations}"
    if (params.gadma_global_maxiter)    lines << "Global maxiter: ${params.gadma_global_maxiter}"
    if (params.gadma_local_maxiter)     lines << "Local maxiter: ${params.gadma_local_maxiter}"
    if (params.gadma_extra_params) lines.addAll(file(params.gadma_extra_params).readLines())
    // checkpoints (and finished results, --gadma_keep_finished) live outside the work directory so a
    // retried / resumed / re-hashed task can pick them up; local or shared filesystems only
    def ck_root = ''
    if (!(params.gadma_checkpoint_dir?.toString()?.toLowerCase() in ['none', 'false', 'off'])) {
        def ckp = file(params.gadma_checkpoint_dir ?: "${params.outdir}/gadma_checkpoints")
        if (ckp.toUri().scheme == 'file') ck_root = "${ckp.toAbsolutePath()}/${meta.id}"
    }
    def quoted = lines.collect { "'" + it.toString().replace("'", "'\\''") + "'" }.join(' ')
    """
    printf '%s\\n' ${quoted} > ${meta.id}.params

    # effective sequence length of this spectrum (see units comment above)
    frac=\$(python -c "import json; d=json.load(open('${sfs_json}')); print(d.get('site_fraction', d['sites_used'] / max(d['parse_stats'].get('sites', 1), 1)))")
    sub=1; lgen=${lgen}; qs=1; qs_applied=0
    if [ "${units_mode}" = "absolute" ]; then
        sub=\$(python -c "import json; print(json.load(open('${sfs_json}')).get('snp_subsample', 1.0))")
        if [ "${auto_L ? 'yes' : 'no'}" = "yes" ]; then
            lgen=\$(python -c "import json; print(json.load(open('${callable}'))['joint_callable_bp'])")
            # share of SNPs kept by the site-quality filters (QUAL / GATK hard filters), which have no
            # callable-site counterpart; scales L only with --scale_length_by_site_filters
            qs=\$(python -c "import json; v=json.load(open('${callable}')).get('site_quality_snp_survival'); print(v if v else 1)")
            if [ "${params.scale_length_by_site_filters ? 'yes' : 'no'}" = "yes" ]; then
                sub=\$(python -c "print(\$sub * \$qs)"); qs_applied=1
            fi
        fi
    fi
    if [ "${units_mode}" = "fixed" ]; then
        L=${params.sequence_length ?: 0}
    else
        L=\$(python -c "print(max(1, int(float('\$lgen') * \$frac * \$sub)))")
    fi
    printf 'Mutation rate: %s\\nSequence length: %s\\nNumber of processes: %s\\n' "${mu}" "\$L" "\${DEMORIGIN_CPUS:-1}" >> ${meta.id}.params

    export MPLBACKEND=Agg
    export OMP_NUM_THREADS=1
    gadma_checkpointed.sh ${meta.id}.params ${meta.id}_gadma "${ck_root}" ${(params.gadma_checkpoint_minutes as int) * 60} ${params.gadma_keep_finished ? 'true' : 'false'} ${fs}

    # While fewer than --min_repeats_agree repeats reach the best log-likelihood, run another batch of
    # --gadma_repeats repeats (same settings, fresh random starts) and merge it in, up to --gadma_max_repeats.
    # Each batch has its own checkpoint, so a killed task resumes the batch it was in.
    nb=1
    while :; do
        read k n need < <(gadma_batches.py agree ${meta.id}_gadma --min-agree ${params.min_repeats_agree})
        [ "\$k" -ge "\$need" ] && break
        if [ \$(( n + ${params.gadma_repeats} )) -gt ${max_repeats} ]; then
            echo "[demorigin] \$k of \$n GADMA repeats reach the best log-likelihood (need \$need); --gadma_max_repeats ${max_repeats} reached" >&2
            break
        fi
        nb=\$(( nb + 1 ))
        echo "[demorigin] \$k of \$n GADMA repeats reach the best log-likelihood (need \$need): running repeat batch \$nb" >&2
        sed -e "s|^Output directory: .*|Output directory: ${meta.id}_gadma_b\$nb|" ${meta.id}.params > batch\$nb.params
        echo "# demorigin repeat batch \$nb" >> batch\$nb.params
        ckb=""
        if [ -n "${ck_root}" ]; then ckb="${ck_root}__batch\$nb"; fi
        gadma_checkpointed.sh batch\$nb.params ${meta.id}_gadma_b\$nb "\$ckb" ${(params.gadma_checkpoint_minutes as int) * 60} ${params.gadma_keep_finished ? 'true' : 'false'} ${fs}
        gadma_batches.py merge ${meta.id}_gadma ${meta.id}_gadma_b\$nb
    done
    nrep=\$(find ${meta.id}_gadma -maxdepth 1 -mindepth 1 -type d -regex '.*/[0-9]+' | wc -l)

    read rt n_res reused < ${meta.id}_gadma/runtime.tsv
    printf '%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n' "${units_mode}" "\$frac" "\$L" "\$rt" "\${DEMORIGIN_CPUS:-1}" "\$nrep" "\$n_res" "\${reused:-0}" "\$sub" "\$lgen" "${auto_L ? 'gvcf' : 'parameter'}" "\$qs" "\$qs_applied" "\$nb" > ${meta.id}_gadma/units_runtime.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
    \$(py_versions.py python gadma moments dadi numpy scipy)
        gadma_patch: \$(gadma_patched.py --patch-id)
END_VERSIONS
    """

    stub:
    """
    mkdir -p ${meta.id}_gadma
    touch ${meta.id}.params ${meta.id}_gadma/best_logLL_model_demes_code.py.yml
    echo '"${task.process}": {gadma: stub}' > versions.yml
    """
}
