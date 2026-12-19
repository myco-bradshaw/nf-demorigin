#!/usr/bin/env nextflow
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    demorigin
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Demographic modelling with GADMA2 + geographic origin / spread inference
    from a population VCF. Structured after the nf-core template.
----------------------------------------------------------------------------------------
*/
nextflow.enable.dsl = 2

include { validateParameters; paramsSummaryLog } from 'plugin/nf-schema'
include { DEMORIGIN } from './workflows/demorigin'

workflow {
    main:
    if (params.help) {
        log.info "Usage: nextflow run . -profile <docker|singularity|conda|wave> (--vcf pops.vcf.gz --popmap popmap.txt | --input samplesheet.csv --reference ref.fa) (--pop_coords coords.csv | --populations populations.csv) --outdir results"
        log.info "See docs/usage.md and nextflow_schema.json for all options; scripts/demorigin_setup.py writes a ready-to-run folder,"
        log.info "and scripts/make_samplesheet.py builds the samplesheet / popmap from a metadata table."
        exit(0)
    }
    // Nextflow >= 26.04 (syntax parser v2) passes command-line values as text: --gadma_repeats 10 arrives as "10".
    // params cannot be retyped here, and text in place of a number or true/false breaks comparisons
    // ("false" counts as true), so stop with the remedy instead of nf-schema's bare type error.
    if (params.damage_mask_bp != null && params.damage_mask_bp.toString() == 'auto')
        error "--damage_mask_bp auto: leave --damage_mask_bp unset for the per-sample damage tail (auto); give a number for a fixed mask (since 1.26.0)."
    def text_typed = cliTextParams()
    if (text_typed) {
        error "These options arrived as text, not numbers or true/false: ${text_typed.collect { n -> '--' + n + ' ' + params[n] }.join(', ')}.\n" +
            "Nextflow ${nextflow.version} reads command-line values as text. Either run with NXF_SYNTAX_PARSER=v1\n" +
            "(run_demorigin.sh, submit_slurm.sh and test_setup.sh from scripts/demorigin_setup.py set it), or put these values\n" +
            "in a params file (-params-file, JSON or YAML), where numbers and true/false keep their type."
    }
    def old_limits = ['max_cpus', 'max_memory', 'max_time'].findAll { n -> params.containsKey(n) }
    if (old_limits) {
        error "${old_limits.collect { n -> '--' + n }.join(', ')}: no longer an option (since 1.26.0, as in nf-core pipelines). Set the\n" +
            "per-task ceilings with process.resourceLimits in a -c config, e.g.\n" +
            "    process { resourceLimits = [ cpus: 16, memory: 64.GB, time: 72.h ] }\n" +
            "or use an institutional profile (-profile clark). A run folder from scripts/demorigin_setup.py:\n" +
            "rerun it with --answers answers.json, which moves them into demorigin.config, and take them out of its params file."
    }
    validateParameters()

    // input: a VCF, or a samplesheet to call variants from
    if (!params.vcf && !params.input) error "Give --vcf (a population VCF) or --input (a samplesheet of FASTQ/BAM files to call variants from)."
    if (params.vcf && params.input)   error "Give either --vcf or --input, not both."
    if (params.vcf && !params.popmap) error "--vcf needs --popmap (sample <tab> population)."
    if (params.input && !params.reference) error "--input needs --reference (the FASTA reads are mapped to)."

    // Never fall back silently to host software inside a container run
    if (workflow.containerEngine && !params.wave_build) {
        def need = [python_container: 'containers/Dockerfile']
        if (!params.skip_gadma) need.gadma_container = 'containers/Dockerfile.gadma'
        if ((!params.skip_structure && !params.pilot) || params.outgroup_genomes) need.tools_container = 'containers/Dockerfile.tools'
        if (params.input) need.calling_container = 'containers/Dockerfile.calling'
        def missing = need.findAll { k, v -> !params[k] }
        if (missing) {
            def names = missing.keySet().collect { it.replace('_container', '') }
            def how = workflow.containerEngine == 'docker'
                ? missing.collect { k, v -> "  docker build -f ${v} -t demorigin-${k.replace('_container','')}:${workflow.manifest.version} containers/  then  --${k} demorigin-${k.replace('_container','')}:${workflow.manifest.version}" }.join('\n') +
                  "\nOr use -profile wave (builds them automatically) or -profile conda."
                : "  bash ${projectDir}/containers/build_singularity.sh <folder> ${names.join(' ')}     (no Docker needed)\n" +
                  names.collect { "  then  --${it}_container <folder>/demorigin-${it}-${workflow.manifest.version}.sif" }.join('\n') +
                  "\nscripts/demorigin_setup.py sets these for you; or use -profile conda (no images)."
            error "Running with ${workflow.containerEngine} but no image is set for: ${missing.keySet().join(', ')}.\n" + how
        }
    }
    log.info paramsSummaryLog(workflow)

    // genotype mask: the depth floor must reach the depth at which a diploid homozygote can pass the GQ filter
    def hom_depth = params.min_gq ? Math.ceil((params.min_gq as double) / 3) + 1 : 0
    if (!params.skip_qc && !(params.ploidy in ['haploid', '1']) && (params.min_gt_depth as int) < hom_depth)
        log.warn "--min_gt_depth ${params.min_gt_depth} with --min_gq ${params.min_gq}: below about ${hom_depth as int} reads a homozygous " +
                 "genotype cannot reach GQ ${params.min_gq} but a heterozygous one can, so the low-depth genotypes that are kept are " +
                 "mostly heterozygous. That inflates heterozygosity, most in low-coverage (museum) samples. Use --min_gt_depth ${hom_depth as int} or more."

    // time units: say which mode the GADMA fits will use (see modules/local/gadma)
    if (params.mutation_rate && !params.callable_length && !params.sequence_length && params.input)
        log.info "--mutation_rate with --input: the genome-wide callable length is counted from the GVCFs (CALLABLE_SITES), so GADMA times will be in generations."
    if (params.mutation_rate && !params.callable_length && !params.sequence_length && !params.input)
        log.warn "--mutation_rate is set but neither --callable_length nor --sequence_length: GADMA times will be in " +
                 "relative units (comparable across sets) and the mutation rate is not used. Add --callable_length for generations."
    if (params.callable_length && !params.mutation_rate && !params.mutation_rate_default)
        log.warn "--callable_length has no effect without --mutation_rate (times stay in relative units)."
    if (!params.mutation_rate && params.mutation_rate_default && (params.callable_length || params.input))
        log.info "No --mutation_rate: GADMA uses the default ${params.mutation_rate_default} per site per generation " +
                 "(Schizophyllum commune parent-offspring estimate). Dates use the temporal-signal rate if the dated " +
                 "specimens give a clock, else the range ${params.mutation_rate_default_range}."
    if (!(params.dating_rate in ['auto', 'temporal', 'given']))
        error "--dating_rate must be auto, temporal or given (got '${params.dating_rate}')"
    if (params.callable_length && params.sequence_length)
        log.warn "Both --callable_length and --sequence_length given: using --callable_length (per-set lengths, comparable times)."
    if (params.sequence_length && params.mutation_rate && !params.callable_length)
        log.warn "--sequence_length gives every population set the same length, so divergence times are NOT comparable " +
                 "across sets. Prefer --callable_length."

    DEMORIGIN()

    workflow.onComplete = {
        log.info(workflow.success
            ? "demorigin finished: open ${params.outdir}/report/demorigin_report.html"
            : "demorigin failed — see .nextflow.log and work dirs")
    }
}

// names of number / integer / boolean parameters (per nextflow_schema.json) whose value is text
def cliTextParams() {
    def schema = new groovy.json.JsonSlurper().parse(file("${projectDir}/nextflow_schema.json").toFile())
    def types = [:]
    def groups = (schema['$defs'] ?: schema['definitions'] ?: [:]).values().toList() + [schema]
    groups.each { g -> (g['properties'] ?: [:]).each { n, p -> types[n] = p['type'] } }
    return types.findAll { n, t -> t in ['integer', 'number', 'boolean'] && params[n] instanceof CharSequence }
        .keySet().toList().sort()
}
