//
// Subworkflow with functionality specific to the myco-bradshaw/nf-demorigin pipeline
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { UTILS_NFSCHEMA_PLUGIN     } from '../../nf-core/utils_nfschema_plugin'
include { paramsSummaryMap          } from 'plugin/nf-schema'
include { completionEmail           } from '../../nf-core/utils_nfcore_pipeline'
include { completionSummary         } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NFCORE_PIPELINE     } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NEXTFLOW_PIPELINE   } from '../../nf-core/utils_nextflow_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO INITIALISE PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_INITIALISATION {

    take:
    version           // boolean: Display version and exit
    validate_params   // boolean: Boolean whether to validate parameters against the schema at runtime
    monochrome_logs   // boolean: Do not use coloured log outputs
    nextflow_cli_args //   array: List of positional nextflow CLI args
    outdir            //  string: The output directory where the results will be saved
    help              // boolean: Display help message and exit
    help_full         // boolean: Show the full help message
    show_hidden       // boolean: Show hidden parameters in the help message

    main:

    ch_versions = channel.empty()

    //
    // Print version and exit if required and dump pipeline parameters to JSON file
    //
    UTILS_NEXTFLOW_PIPELINE (
        version,
        true,
        outdir,
        workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1
    )

    //
    // Options that no longer exist, or values the command line passed as text: stop with the remedy
    // before nf-schema's bare type errors (not needed for --help)
    //
    if (!help && !help_full) {
        checkRetiredParameters()
    }

    //
    // Validate parameters and generate parameter summary to stdout
    //
    def before_text = ""
    def after_text = """
    Documentation: ${workflow.manifest.homePage}/blob/main/docs/usage.md
    Cite the tools listed in ${workflow.manifest.homePage}/blob/main/CITATIONS.md
    """.stripIndent()
    def command = "nextflow run ${workflow.manifest.name} -profile <singularity/docker/conda/.../institute> " +
        "(--vcf pops.vcf.gz --popmap popmap.txt | --input samplesheet.csv --reference ref.fa) " +
        "(--pop_coords coords.csv | --populations populations.csv) --outdir <OUTDIR>"
    UTILS_NFSCHEMA_PLUGIN (
        workflow,
        validate_params,
        null,
        help,
        help_full,
        show_hidden,
        before_text,
        after_text,
        command,
        null
    )

    //
    // Check config provided to the pipeline
    //
    UTILS_NFCORE_PIPELINE (
        nextflow_cli_args
    )

    //
    // Custom validation for pipeline parameters
    //
    validateInputParameters()

    emit:
    versions    = ch_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW FOR PIPELINE COMPLETION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_COMPLETION {

    take:
    email           //  string: email address
    email_on_fail   //  string: email address sent on pipeline failure
    plaintext_email // boolean: Send plain-text email instead of HTML
    outdir          //    path: Path to output directory where results will be published
    monochrome_logs // boolean: Disable ANSI colour codes in log output
    multiqc_report  //  string: Path to MultiQC report

    main:
    summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def multiqc_reports = multiqc_report.toList()

    //
    // Completion email and summary
    //
    workflow.onComplete {
        if (email || email_on_fail) {
            completionEmail(
                summary_params,
                email,
                email_on_fail,
                plaintext_email,
                outdir,
                monochrome_logs,
                multiqc_reports.isBound() ? multiqc_reports.getVal() : [],
            )
        }

        completionSummary(monochrome_logs)
        completionReportHint(outdir)
    }

    workflow.onError {
        log.error "Pipeline failed. See .nextflow.log and the failed task's work directory; docs/usage.md lists common problems."
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// Retired options and text-typed values (Nextflow >= 26.04 reads command-line values as text)
//
def checkRetiredParameters() {
    if (params.damage_mask_bp != null && params.damage_mask_bp.toString() == 'auto') {
        error "--damage_mask_bp auto: leave --damage_mask_bp unset for the per-sample damage tail (auto); give a number for a fixed mask (since 1.26.0)."
    }
    // params cannot be retyped here, and text in place of a number or true/false breaks comparisons
    // ("false" counts as true), so stop with the remedy instead of nf-schema's bare type error
    def text_typed = cliTextParams()
    if (text_typed) {
        error "These options arrived as text, not numbers or true/false: ${text_typed.collect { n -> '--' + n + ' ' + params[n] }.join(', ')}.\n" +
            "Nextflow ${nextflow.version} reads command-line values as text. Either put these values in a params file\n" +
            "(-params-file params.yaml, as scripts/demorigin_setup.py writes), where numbers and true/false keep their\n" +
            "type, or run with NXF_SYNTAX_PARSER=v1 (run scripts made by the setup before 1.26 set it)."
    }
    def old_rates = ['mutation_rate_default', 'mutation_rate_default_range'].findAll { n -> params.containsKey(n) }
    if (old_rates) {
        error "${old_rates.collect { n -> '--' + n }.join(', ')}: no longer an option (since 1.26.0). The pipeline has no built-in mutation\n" +
            "rate any more, because the old one was a mushroom's. Give your organism's rate with --mutation_rate and\n" +
            "--mutation_rate_range. The old built-in values were 2.0e-8 and 3.6e-9,4.1e-8."
    }
    def old_limits = ['max_cpus', 'max_memory', 'max_time'].findAll { n -> params.containsKey(n) }
    if (old_limits) {
        error "${old_limits.collect { n -> '--' + n }.join(', ')}: no longer an option (since 1.26.0, as in nf-core pipelines). Set the\n" +
            "per-task ceilings with process.resourceLimits in a -c config, e.g.\n" +
            "    process { resourceLimits = [ cpus: 16, memory: 64.GB, time: 72.h ] }\n" +
            "or use an institutional profile (-profile clark). A run folder from scripts/demorigin_setup.py:\n" +
            "rerun the setup with --answers answers.json, which writes params.yaml without them (and local.config with\n" +
            "the ceilings when you run on one machine)."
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

//
// Where the science report is, once the run succeeded
//
def completionReportHint(outdir) {
    if (workflow.success) {
        log.info "demorigin finished: open ${outdir}/report/demorigin_report.html"
    }
}

//
// --demography as a list: ['gadma'], ['diyabc'], both, or [] for none (--skip_gadma takes gadma out)
//
def demographyMethods() {
    def asked = (params.demography ?: 'none').toString().toLowerCase().split(/[\s,+]+/).findAll { it }.unique() as List
    def bad = asked.findAll { !(it in ['gadma', 'diyabc', 'none']) }
    if (bad) error "--demography ${bad.join(', ')}: choose gadma, diyabc, gadma,diyabc or none."
    if ('none' in asked && asked.size() > 1) error "--demography none cannot be combined with another method."
    return asked.findAll { it != 'none' && !(it == 'gadma' && params.skip_gadma) }
}

//
// What DIYABC needs before anything runs
//
def checkDiyabcParameters() {
    if (params.pilot) {
        log.warn "--pilot tests GADMA only: DIYABC is left out of this run."
        return
    }
    if (params.diyabc_scenarios) {
        if (params.diyabc_source || params.diyabc_regions)
            error "Give --diyabc_scenarios, or --diyabc_source with --diyabc_regions, not both."
        if (params.diyabc_test_origin)
            error "--diyabc_test_origin writes its own histories from --diyabc_source and --diyabc_regions: leave out --diyabc_scenarios."
        return
    }
    def regions = (params.diyabc_regions ?: '').toString().split(',').collect { it.trim() }.findAll { it }
    if (!params.diyabc_source || !regions)
        error "--demography diyabc needs to know what to compare: --diyabc_source (the population nearest to where the others came from) and\n" +
              "--diyabc_regions (the two or three populations whose spread is asked about), for example\n" +
              "    --diyabc_source Mainland --diyabc_regions 'North,South,Islands'\n" +
              "or your own histories with --diyabc_scenarios (docs/usage.md, 'Choosing the demographic method')."
    if (!(regions.size() in [2, 3]) || regions.unique(false).size() != regions.size() || params.diyabc_source.toString() in regions)
        error "--diyabc_regions takes two or three different populations, without the source (got ${regions.join(', ')}). " +
              "For more regions write your own histories (--diyabc_scenarios)."
    if (params.diyabc_second_arrival && !(params.diyabc_second_arrival.toString() in regions))
        error "--diyabc_second_arrival ${params.diyabc_second_arrival} is not one of --diyabc_regions (${regions.join(', ')})."
}

//
// Check and validate pipeline parameters
//
def validateInputParameters() {
    def methods = demographyMethods()
    if ('diyabc' in methods) checkDiyabcParameters()
    // population refinement: auto needs this run's structure and introductions steps
    def rp = params.refine_populations?.toString()
    if (rp == 'auto') {
        def why = params.pilot ? '--pilot' : params.skip_structure ? '--skip_structure' : params.skip_introductions ? '--skip_introductions' : null
        if (why) error "--refine_populations auto refines from this run's introductions, which ${why} turns off. " +
                       "Point --refine_populations to a finished run's --outdir (or to a refinement's samples table) instead, or turn it off."
    }
    if (!(params.refine_split_evidence in ['moderate', 'strong']))
        error "--refine_split_evidence must be moderate or strong (got ${params.refine_split_evidence})"
    // input: a VCF, or a samplesheet to call variants from
    if (!params.vcf && !params.input) error "Give --vcf (a population VCF) or --input (a samplesheet of FASTQ/BAM files to call variants from)."
    if (params.vcf && params.input)   error "Give either --vcf or --input, not both."
    if (params.vcf && !params.popmap) error "--vcf needs --popmap (sample <tab> population)."
    if (params.input && !params.reference) error "--input needs --reference (the FASTA reads are mapped to)."

    // the tiered SLURM settings need this cluster's partitions
    def tiered = 'slurm_tiered' in workflow.profile.tokenize(',') || workflow.configFiles.any { it.name == 'slurm_tiered.config' }
    if (tiered && !(params.slurm_queues && params.slurm_hours))
        error "The tiered SLURM settings need your cluster's partitions: --slurm_queues 'short,long,unlimited' (names; see sinfo) and\n" +
              "--slurm_hours 'h1,h2,h3', the hours each may run (just under its limit), for example '23,143,1440'.\n" +
              "At Clark University use -profile clark, which sets both."

    // Never fall back silently to host software inside a container run: each environment needs its prebuilt
    // image (conf/containers_<engine>.config) or an override (--<name>_container)
    if (workflow.containerEngine && !params.wave_build) {
        def need = ['python']
        if ('gadma' in methods) need << 'gadma'
        if ('diyabc' in methods && !params.pilot) need << 'diyabc'
        if ((!params.skip_structure && !params.pilot) || params.outgroup_genomes) need << 'tools'
        if (params.input) need << 'calling'
        def prebuilt = new groovy.json.JsonSlurper().parse(file("${projectDir}/assets/containers.json").toFile())
        def engine_key = workflow.containerEngine in ['singularity', 'apptainer'] ? 'singularity' : 'docker'
        def missing = need.findAll { n -> !params.get(n + "_container") && !prebuilt[n]?.get(engine_key) }
        if (missing) {
            error "Running with ${workflow.containerEngine}, but this version has no prebuilt image yet for: ${missing.join(', ')}.\n" +
                  "  Use -profile conda, or -profile wave (builds the images on the fly), or build them yourself:\n" +
                  "  bash ${projectDir}/containers/build_singularity.sh <folder> ${missing.join(' ')}\n" +
                  missing.collect { "  then  --${it}_container <folder>/demorigin-${it}-${workflow.manifest.version}.sif" }.join('\n')
        }
    }

    // genotype mask: the depth floor must reach the depth at which a diploid homozygote can pass the GQ filter
    def hom_depth = params.min_gq ? Math.ceil((params.min_gq as double) / 3) + 1 : 0
    if (!params.skip_qc && !(params.ploidy in ['haploid', '1']) && (params.min_gt_depth as int) < hom_depth)
        log.warn "--min_gt_depth ${params.min_gt_depth} with --min_gq ${params.min_gq}: below about ${hom_depth as int} reads a homozygous " +
                 "genotype cannot reach GQ ${params.min_gq} but a heterozygous one can, so the low-depth genotypes that are kept are " +
                 "mostly heterozygous. That inflates heterozygosity, most in low-coverage (museum) samples. Use --min_gt_depth ${hom_depth as int} or more."

    // time units: say which mode the GADMA fits will use (see modules/local/gadma)
    def gr = params.gadma_repeats as int
    def gm = params.gadma_max_repeats as int
    if (gm > gr && gm < 2 * gr)
        log.warn "--gadma_max_repeats ${gm} with --gadma_repeats ${gr}: no second batch of ${gr} repeats fits under the cap, so " +
                 "fits whose repeats disagree get no extra batch. Use ${2 * gr} or more (or 0 for ${3 * gr}), or ${gr} for no extra batches."
    if (gm > 0 && gm < gr)
        log.warn "--gadma_max_repeats ${gm} is below --gadma_repeats ${gr}: the first batch already runs ${gr} repeats and no more are added."
    if (params.mutation_rate && !params.callable_length && !params.sequence_length && params.input)
        log.info "--mutation_rate with --input: the genome-wide callable length is counted from the GVCFs (CALLABLE_SITES), so GADMA times will be in generations."
    if (params.mutation_rate && !params.callable_length && !params.sequence_length && !params.input)
        log.warn "--mutation_rate is set but neither --callable_length nor --sequence_length: GADMA times will be in " +
                 "relative units (comparable across sets) and the mutation rate is not used. Add --callable_length for generations."
    if ('gadma' in methods && !params.mutation_rate)
        log.warn "No --mutation_rate: GADMA's split times will be relative (comparable between population sets, but not generations or\n" +
                 "years). For dates give a rate for your organism, per site per generation, and its uncertainty (--mutation_rate_range);\n" +
                 "docs/usage.md, 'Which mutation rate?', lists published rates." +
                 (params.mutation_rate_range ? "\n--mutation_rate_range alone has no effect: it widens the dates that --mutation_rate gives." : "")
    if (!(params.dating_rate in ['auto', 'temporal', 'given']))
        error "--dating_rate must be auto, temporal or given (got '${params.dating_rate}')"
    if (params.callable_length && params.sequence_length)
        log.warn "Both --callable_length and --sequence_length given: using --callable_length (per-set lengths, comparable times)."
    if (params.sequence_length && params.mutation_rate && !params.callable_length)
        log.warn "--sequence_length gives every population set the same length, so divergence times are NOT comparable " +
                 "across sets. Prefer --callable_length."
}

//
// Generate methods description for MultiQC
//
def toolCitationText() {
    def methods = demographyMethods()
    def citation_text = [
            "Tools used in the workflow included:",
            'gadma' in methods ? "GADMA2 (Noskova et al. 2023), moments (Jouganous et al. 2017), demes (Gower et al. 2022)," : "",
            'diyabc' in methods ? "DIYABC Random Forest (Collin et al. 2021)," : "",
            "bcftools (Danecek et al. 2021),",
            params.input ? "fastp (Chen et al. 2018), bwa-mem2 (Vasimuddin et al. 2019), GATK4 (Poplin et al. 2017)," : "",
            "and MultiQC (Ewels et al. 2016)",
            "."
        ].findAll { it }.join(' ').trim()

    return citation_text
}

def toolBibliographyText() {
    def methods = demographyMethods()
    def reference_text = [
            'gadma' in methods ? "<li>Noskova, E., Abramov, N., Iliutkin, S., Sidorin, A., Dobrynin, P., & Ulyantsev, V. (2023). GADMA2: more efficient and flexible demographic inference from genetic data. GigaScience, 12, giad059. doi: 10.1093/gigascience/giad059</li>" : "",
            'gadma' in methods ? "<li>Jouganous, J., Long, W., Ragsdale, A. P., & Gravel, S. (2017). Inferring the joint demographic history of multiple populations: beyond the diffusion approximation. Genetics, 206(3), 1549–1567. doi: 10.1534/genetics.117.200493</li>" : "",
            'gadma' in methods ? "<li>Gower, G., Ragsdale, A. P., Bisschop, G., Gutenkunst, R. N., Hartfield, M., Noskova, E., et al. (2022). Demes: a standard format for demographic models. Genetics, 222(3), iyac131. doi: 10.1093/genetics/iyac131</li>" : "",
            'diyabc' in methods ? "<li>Collin, F.-D., Durif, G., Raynal, L., Lombaert, E., Gautier, M., Vitalis, R., Marin, J.-M., & Estoup, A. (2021). Extending approximate Bayesian computation with supervised machine learning to infer demographic history from genetic polymorphisms using DIYABC Random Forest. Molecular Ecology Resources, 21(8), 2598–2613. doi: 10.1111/1755-0998.13413</li>" : "",
            "<li>Danecek, P., Bonfield, J. K., Liddle, J., Marshall, J., Ohan, V., Pollard, M. O., et al. (2021). Twelve years of SAMtools and BCFtools. GigaScience, 10(2), giab008. doi: 10.1093/gigascience/giab008</li>",
            params.input ? "<li>Chen, S., Zhou, Y., Chen, Y., & Gu, J. (2018). fastp: an ultra-fast all-in-one FASTQ preprocessor. Bioinformatics, 34(17), i884–i890. doi: 10.1093/bioinformatics/bty560</li>" : "",
            params.input ? "<li>Vasimuddin, M., Misra, S., Li, H., & Aluru, S. (2019). Efficient architecture-aware acceleration of BWA-MEM for multicore systems. IEEE IPDPS 2019, 314–324. doi: 10.1109/IPDPS.2019.00041</li>" : "",
            params.input ? "<li>Poplin, R., Ruano-Rubio, V., DePristo, M. A., Fennell, T. J., Carneiro, M. O., Van der Auwera, G. A., et al. (2017). Scaling accurate genetic variant discovery to tens of thousands of samples. bioRxiv 201178. doi: 10.1101/201178</li>" : "",
            "<li>Ewels, P., Magnusson, M., Lundin, S., & Käller, M. (2016). MultiQC: summarize analysis results for multiple tools and samples in a single report. Bioinformatics, 32(19), 3047–3048. doi: 10.1093/bioinformatics/btw354</li>"
        ].findAll { it }.join(' ').trim()

    return reference_text
}

def methodsDescriptionText(mqc_methods_yaml) {
    // Convert  to a named map so can be used as with familiar NXF ${workflow} variable syntax in the MultiQC YML file
    def meta = [:]
    meta.workflow = workflow.toMap()
    meta["manifest_map"] = workflow.manifest.toMap()

    // Pipeline DOI
    if (meta.manifest_map.doi) {
        // Using a loop to handle multiple DOIs
        // Removing `https://doi.org/` to handle pipelines using DOIs vs DOI resolvers
        // Removing ` ` since the manifest.doi is a string and not a proper list
        def temp_doi_ref = ""
        def manifest_doi = meta.manifest_map.doi.tokenize(",")
        manifest_doi.each { doi_ref ->
            temp_doi_ref += "(doi: <a href=\'https://doi.org/${doi_ref.replace("https://doi.org/", "").replace(" ", "")}\'>${doi_ref.replace("https://doi.org/", "").replace(" ", "")}</a>), "
        }
        meta["doi_text"] = temp_doi_ref.substring(0, temp_doi_ref.length() - 2)
    } else meta["doi_text"] = ""
    meta["nodoi_text"] = meta.manifest_map.doi ? "" : "<li>If available, make sure to update the text to include the Zenodo DOI of version of the pipeline used. </li>"

    // Tool references
    meta["tool_citations"] = ""
    meta["tool_bibliography"] = ""

    meta["tool_citations"] = toolCitationText().replaceAll(", \\.", ".").replaceAll("\\. \\.", ".").replaceAll(", \\.", ".")
    meta["tool_bibliography"] = toolBibliographyText()


    def methods_text = mqc_methods_yaml.text

    def engine =  new groovy.text.SimpleTemplateEngine()
    def description_html = engine.createTemplate(methods_text).make(meta)

    return description_html.toString()
}

//
// nf-core modules report their versions as [ process, tool, version ] tuples; the pipeline's own steps write
// versions.yml files. This turns the tuples into such files, so both reach the report and MultiQC alike.
//
def versionTuplesToYaml(ch) {
    return ch.unique().collectFile { proc, tool, ver ->
        // the version quoted (YAML): a stub run, or a tool missing from PATH, leaves an error message there
        def v = ver.toString().readLines().find { it.trim() } ?: ''
        [ "${proc.tokenize(':')[-1]}.${tool}.versions.yml", "\"${proc}\":\n    ${tool}: '${v.trim().replace("'", "''")}'\n" ]
    }
}
