/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { PREPARE_DATA     } from '../subworkflows/local/prepare_data'
include { GADMA_INFERENCE; gadmaPlan } from '../subworkflows/local/gadma_inference'
include { DIYABC_INFERENCE } from '../subworkflows/local/diyabc_inference'
include { HAPLOTYPE_CHECKS } from '../modules/local/haplotype_checks/main'
include { ORIGIN_INFERENCE } from '../subworkflows/local/origin_inference'
include { STRUCTURE        } from '../subworkflows/local/structure'
include { LINEAGE_DATING   } from '../subworkflows/local/lineage_dating'
include { REFINE_POPULATIONS } from '../modules/local/refine_populations/main'
include { REPORT           } from '../modules/local/report/main'
include { EXPORT_RESULTS   } from '../modules/local/export_results/main'
include { OLD_SAMPLE_SENSITIVITY } from '../modules/local/old_sample_sensitivity/main'
include { VARIANT_CALLING; parseSamplesheet } from '../subworkflows/local/variant_calling'
include { CALLABLE_SITES } from '../modules/local/callable_sites/main'
include { CALLABLE_SITES as SAMPLE_CALLABLE } from '../modules/local/callable_sites/main'
include { GENOTYPE_QC    } from '../modules/local/genotype_qc/main'
include { TEMPORAL_SIGNAL } from '../modules/local/temporal_signal/main'
include { MULTIQC                } from '../modules/nf-core/multiqc/main'
include { paramsSummaryMap       } from 'plugin/nf-schema'
include { paramsSummaryMultiqc   } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText; demographyMethods } from '../subworkflows/local/utils_nfcore_demorigin_pipeline'

workflow DEMORIGIN {

    take:
    multiqc_config              // string: custom MultiQC config, or null
    multiqc_logo                // string: logo for the MultiQC report, or null
    multiqc_methods_description // string: custom methods description, or null
    outdir                      // string: results folder

    main:
    ch_versions = channel.empty()
    ch_multiqc_files = channel.empty()

    // Population selection (--populations: a list, or a table with coordinates / outgroup / origin columns)
    // and sample exclusion (--exclude_samples). Without them every popmap / samplesheet population is used.
    def popsel     = readPopulationSelection(params.populations)
    def excluded   = readSampleList(params.exclude_samples)
    def selecting  = popsel != null || excluded
    checkPopulationTable(popsel)
    // coordinates: needed by the origin step only (without them the report has no maps)
    def coords_text = params.pop_coords ? null : coordsFromTable(popsel)
    def has_coords  = params.pop_coords || coords_text
    ch_coords   = params.pop_coords ? channel.fromPath(params.pop_coords, checkIfExists: true).first()
        : coords_text ? channel.of(coords_text).collectFile(name: 'pop_coords_from_table.csv').first()
        : channel.value([])
    ch_call_qc  = channel.empty()
    ch_mapping  = channel.value([])
    def has_years = params.sample_years as boolean
    // [sample, population] pairs of this run (popmap, or the samplesheet below): the refinement is applied to them
    def sample_pop = params.popmap ? popmapEntries(params.popmap) : []
    ch_years    = params.sample_years ? channel.fromPath(params.sample_years, checkIfExists: true).first() : channel.value([])
    // per-sample ploidy: samples listed as haploid get haploid genotypes (one chromosome each) after the
    // site filter; the others keep --ploidy. From --sample_ploidy (sample,ploidy) or the samplesheet column.
    def global_haploid = params.ploidy in ['haploid', '1']
    def readPloidy = { f ->
        file(f, checkIfExists: true).readLines().findAll { it.trim() && !it.startsWith('#') }
            .collect { it.trim().split(/[\s,]+/) }
            .findAll { it.size() >= 2 && it[1].toLowerCase() != 'ploidy' }        // skip a header row
            .collectEntries { r ->
                def v = r[1].toLowerCase()
                if (!(v in ['haploid', 'diploid', '1', '2'])) error "--sample_ploidy ${f}: ploidy of ${r[0]} must be haploid, diploid, 1 or 2 (got '${r[1]}')"
                [r[0], v in ['haploid', '1'] ? 1 : 2]
            }
    }
    def ploidy_of = params.sample_ploidy ? readPloidy.call(params.sample_ploidy) : [:]
    // sample names of this run (samplesheet or popmap), to catch misspelt --sample_ploidy entries
    def known = sample_pop.collect { it[0] }

    if (params.input) {
        //
        // 0. Variant calling from reads/BAMs (--input samplesheet): fastp -> bwa-mem2 -> MarkDuplicates ->
        //    (historical: end masking) -> HaplotypeCaller GVCF -> GenomicsDBImport + GenotypeGVCFs
        //
        def rows = parseSamplesheet(params.input)
        if (selecting) {
            rows = selectEntries(rows.collect { r -> [r.id, r.population, r] }, popsel, excluded, 'samplesheet').collect { it[2] }
        }
        known = rows.collect { it.id }.unique()
        if (!params.sample_ploidy) ploidy_of = rows.collectEntries { [it.id, it.ploidy] }
        else rows.each { r -> if (ploidy_of.containsKey(r.id) && ploidy_of[r.id] != r.ploidy)
            log.warn "sample ${r.id}: --sample_ploidy says ${ploidy_of[r.id] == 1 ? 'haploid' : 'diploid'}, the samplesheet/--ploidy ${r.ploidy == 1 ? 'haploid' : 'diploid'}: calling uses the samplesheet, the genotypes afterwards --sample_ploidy" }
        if (!params.popmap) sample_pop = rows.collect { [it.id, it.population] }.unique()
        VARIANT_CALLING ( rows )
        ch_vcf      = VARIANT_CALLING.out.vcf
        ch_call_qc  = VARIANT_CALLING.out.qc
        ch_mapping  = VARIANT_CALLING.out.mapping.ifEmpty([])
        ch_versions = ch_versions.mix(VARIANT_CALLING.out.versions)
        ch_multiqc_files = ch_multiqc_files.mix(VARIANT_CALLING.out.multiqc)
        // popmap from the samplesheet unless one is given (e.g. to regroup samples without recalling)
        ch_popmap = params.popmap
            ? (selecting ? channel.of(selectedPopmapText(params.popmap, popsel, excluded)).collectFile(name: 'popmap_selected.txt').first() : channel.fromPath(params.popmap, checkIfExists: true).first())
            : channel.of(rows.collect { "${it.id}\t${it.population}" }.unique().join('\n') + '\n')
                .collectFile(name: 'popmap_from_input.txt').first()
        // collection years from the samplesheet feed the old-specimen analyses unless --sample_years is set
        if (!params.sample_years && rows.any { it.year }) {
            def yrs = rows.collect { "${it.id},${it.year ?: 'N/A'}" }.unique()
            ch_years  = channel.of((['sample,year'] + yrs).join('\n') + '\n').collectFile(name: 'sample_years_from_input.csv').first()
            has_years = true
        }
    } else {
        ch_vcf    = channel.fromPath(params.vcf, checkIfExists: true).map { [ [id: file(params.vcf).simpleName], it ] }
        ch_popmap = selecting ? channel.of(selectedPopmapText(params.popmap, popsel, excluded)).collectFile(name: 'popmap_selected.txt').first()
                              : channel.fromPath(params.popmap, checkIfExists: true).first()
    }
    if (selecting && params.popmap) {
        sample_pop = sample_pop.findAll { e -> (popsel == null || e[1] in popsel.names || e[1] == params.outgroup_pop) && !(e[0] in excluded) }
        known      = sample_pop.collect { it[0] }
    }
    checkPopulationNames(sample_pop)
    if (has_coords && !params.skip_origin && !params.pilot) checkCoordinates(sample_pop, popsel)

    // haploid entries for samples this run does not have are probably misspelt: say so (they would be ignored)
    def unknown = ploidy_of.findAll { k, v -> v == 1 && known && !(k in known) }.keySet().sort()
    if (unknown)
        log.warn "--sample_ploidy lists haploid samples that are not in the ${params.input ? 'samplesheet' : 'popmap'} (ignored): ${unknown.join(', ')}"
    if (global_haploid && ploidy_of.any { _k, v -> v == 2 })
        error "--ploidy haploid makes every sample haploid, but some samples are marked diploid; use --ploidy auto (or diploid) and mark only the haploid samples"
    def haploid_samples = global_haploid ? [] : ploidy_of.findAll { k, v -> v == 1 && !(k in unknown) }.keySet().sort()
    if (haploid_samples)
        log.info "Haploid samples (${haploid_samples.size()}; one chromosome each, heterozygous calls set to missing): ${haploid_samples.join(', ')}"
    ch_haploid = haploid_samples
        ? channel.of(haploid_samples.join('\n') + '\n').collectFile(name: 'haploid_samples.txt').first()
        : channel.value([])

    // Population refinement (--refine_populations off | auto | <previous run folder> | <samples table>):
    // the population models (GADMA, psi/TDOA, the diversity cline, the temporal step's populations) use the
    // refined populations: regions split into lineages, small ones left out. QC, structure, introductions and
    // the old-specimen analyses keep the original populations.
    def refinement = refinementMode()
    def refine = refinement.mode == 'table' ? readRefinement(refinement.path) : [:]
    if (refine) checkRefinement(refine, sample_pop, popsel, refinement.path)
    def refining = refinement.mode != 'off'
    // wrong --pop_sets names stop the run here, not after the QC (refined names: checkRefinement)
    def methods    = demographyMethods()          // --demography: gadma, diyabc, both or none
    def use_gadma  = 'gadma' in methods
    def use_diyabc = 'diyabc' in methods && !params.pilot
    if (use_gadma && !refining) gadmaPlan(sample_pop.collect { it[1] }, true)
    if (use_diyabc && refinement.mode in ['off', 'table'])
        checkDiyabcPopulations(modelPopNames(sample_pop, refine) + modelPopNames(sample_pop, [:]))

    //
    // 1. VCF QC (site + genotype filters, sample QC, clone correction) and final filtering
    //
    // per-sample callable bp (independent of which samples pass QC) for the mixture check in PREPARE_DATA
    ch_sample_callable = channel.value([])
    if (params.input && !params.skip_genotype_qc) {
        SAMPLE_CALLABLE (
            VARIANT_CALLING.out.gvcfs
                .toSortedList { a, b -> a[0].id <=> b[0].id }
                .map { l -> [ l.collect { it[0].id }, l.collect { it[1] }, l.collect { it[2] } ] },
            ch_popmap,
            channel.value([]),
            channel.value([]),
            VARIANT_CALLING.out.ref
        )
        ch_sample_callable = SAMPLE_CALLABLE.out.json
        ch_versions = ch_versions.mix(SAMPLE_CALLABLE.out.versions)
    }

    PREPARE_DATA ( ch_vcf, ch_popmap, ch_years, ch_sample_callable, ch_haploid )
    ch_versions = ch_versions.mix(PREPARE_DATA.out.versions)
    ch_multiqc_files = ch_multiqc_files.mix(PREPARE_DATA.out.stats.map { it[1] })
    ch_popmap_qc = PREPARE_DATA.out.popmap
    //
    // 1b. Callable sites from the GVCFs (--input): genome-wide callable length for absolute units and
    //     diversity per callable bp, under the same depth/GQ/call-rate rules as the SNPs
    //
    ch_callable = channel.value([])
    if (params.input && params.skip_qc)
        log.warn "--skip_qc with --input: the SNPs are not genotype-masked or depth-capped, so the callable sites are " +
                 "counted without those rules too (any called position); absolute units are then only as good as the raw calls"
    if (params.input) {
        CALLABLE_SITES (
            VARIANT_CALLING.out.gvcfs
                .toSortedList { a, b -> a[0].id <=> b[0].id }
                .map { l -> [ l.collect { it[0].id }, l.collect { it[1] }, l.collect { it[2] } ] },
            ch_popmap_qc,
            PREPARE_DATA.out.site_summary,
            // SnpGap acts on the raw joint VCF; with --skip_qc no site filter runs, so nothing to mirror
            params.skip_qc ? channel.value([]) : ch_vcf.map { it[1] }.first(),
            VARIANT_CALLING.out.ref
        )
        ch_callable = CALLABLE_SITES.out.json
        ch_call_qc  = ch_call_qc.mix(CALLABLE_SITES.out.json, CALLABLE_SITES.out.tsv)
        ch_versions = ch_versions.mix(CALLABLE_SITES.out.versions)
    }

    //
    // 1c. Genotype QC from allele depths: mixed/contaminated samples, reference bias, diversity per bp
    //
    ch_per_bp = channel.value([])
    if (!params.skip_genotype_qc) {
        GENOTYPE_QC ( PREPARE_DATA.out.untrimmed, ch_popmap_qc, ch_callable, ch_mapping, ch_years, PREPARE_DATA.out.mixture,
                      params.skip_qc ? ch_haploid : channel.value([]) )
        ch_call_qc  = ch_call_qc.mix(GENOTYPE_QC.out.samples, GENOTYPE_QC.out.populations, GENOTYPE_QC.out.json, GENOTYPE_QC.out.png)
        ch_versions = ch_versions.mix(GENOTYPE_QC.out.versions)
        if (params.input) ch_per_bp = GENOTYPE_QC.out.populations
    }

    //
    // 3b. Population structure and admixture (f-statistics, ADMIXTURE, TreeMix, introductions)
    //
    ch_structure = channel.value([])
    ch_lineage   = channel.value([])
    if (!params.skip_structure && !params.pilot) {
        STRUCTURE ( PREPARE_DATA.out.thinned, ch_popmap_qc, PREPARE_DATA.out.vcf, ch_years )
        ch_structure = STRUCTURE.out.files.ifEmpty([])
        ch_versions  = ch_versions.mix(STRUCTURE.out.versions)
        // 3c. a region holding more than one lineage: date each lineage (introduction) against its source
        if (use_gadma && !params.skip_introductions && params.lineage_dating) {
            LINEAGE_DATING ( PREPARE_DATA.out.vcf, STRUCTURE.out.lineages, ch_callable )
            ch_lineage  = LINEAGE_DATING.out.files.collect().ifEmpty([])
            ch_versions = ch_versions.mix(LINEAGE_DATING.out.versions)
        }
    }

    //
    // 2a. Population refinement: the samples table (sample -> refined population, '' = left out of the models)
    //
    ch_refine_table = channel.value([])
    ch_refine_files = channel.empty()
    if (refinement.mode == 'table') {
        ch_refine_table = channel.value(file(refinement.path, checkIfExists: true))
    } else if (refinement.mode in ['auto', 'run']) {
        def wanted = ['introductions_regions.tsv', 'introductions_lineages.tsv', 'sample_qc.tsv']
        ch_run_files = refinement.mode == 'auto'
            ? STRUCTURE.out.files.mix(PREPARE_DATA.out.qc).flatten().filter { it.name in wanted }.collect()
            : channel.value(previousRunFiles(refinement.path, wanted))
        REFINE_POPULATIONS (
            ch_run_files,
            ch_popmap_qc,
            ch_coords,
            params.sample_coords ? channel.fromPath(params.sample_coords, checkIfExists: true).first() : channel.value([]),
            refinement.mode == 'auto' ? 'this run' : refinement.path.toString()
        )
        // checked against the samples that passed QC: the refinement only sees those (the rest are already out)
        ch_refine_table = REFINE_POPULATIONS.out.samples
            .combine(ch_popmap_qc)
            .map { t, pm ->
                def kept = pm.readLines().findAll { it.trim() && !it.startsWith('#') }.collect { it.trim().split(/\s+/)[0] }
                checkRefinement(readRefinement(t.toString()), sample_pop.findAll { it[0] in kept }, null, null)
                t
            }
            .first()
        ch_refine_files = REFINE_POPULATIONS.out.populations.mix(REFINE_POPULATIONS.out.md, REFINE_POPULATIONS.out.pop_coords)
        ch_versions = ch_versions.mix(REFINE_POPULATIONS.out.versions)
    }

    // the population models' popmap (the QC popmap with the refinement applied: relabelled / left out), their
    // population names, their coordinates (refined populations added to the given ones), and each refined
    // population's original region (the cline divides diversity by the region's callable length)
    ch_popmap_model = ch_popmap_qc
    // names in the input's order (the first label is the ancestral lineage), of the populations the QC left samples in
    ch_model_names  = ch_popmap_qc.map { pm -> presentPops(modelPopNames(sample_pop, [:]), pm) }
    ch_coords_model = ch_coords
    ch_pop_region   = channel.value([])
    if (refining) {
        ch_popmap_model = ch_popmap_qc.combine(ch_refine_table)
            .map { pm, t -> refinedPopmapText(pm, readRefinement(t.toString())) }
            .collectFile(name: 'popmap_model.txt')
            .first()
        ch_model_names = ch_refine_table.combine(ch_popmap_model)
            .map { t, pm -> presentPops(modelPopNames(sample_pop, readRefinement(t.toString())), pm) }
            .first()
        ch_pop_region  = ch_refine_table
            .map { t ->
                def r = readRefinement(t.toString())
                sample_pop.collect { sp -> [r.containsKey(sp[0]) ? r[sp[0]] : sp[1], sp[1]] }.findAll { it[0] }.unique()
                    .collect { "${it[0]}\t${it[1]}" }.join('\n') + '\n'
            }
            .collectFile(name: 'pop_region.tsv')
            .first()
        if (refinement.mode != 'table' && has_coords) {
            ch_coords_model = ch_coords.combine(REFINE_POPULATIONS.out.pop_coords)
                .map { given, refined -> mergedCoordsText(given, refined) }
                .collectFile(name: 'pop_coords_model.csv')
                .first()
        }
    }

    //
    // 2. GADMA: one run per population set x candidate topology
    //
    ch_summaries = channel.empty()
    ch_model_pngs = channel.empty()
    ch_ci = channel.empty()
    ch_full_fits = channel.value(0)
    ch_trees = channel.empty()
    if (use_gadma) {
        GADMA_INFERENCE ( PREPARE_DATA.out.vcf, ch_popmap_model, ch_model_names, ch_callable, ch_years, has_years, ch_haploid )
        ch_summaries  = GADMA_INFERENCE.out.summaries
        ch_model_pngs = GADMA_INFERENCE.out.pngs
        ch_ci         = GADMA_INFERENCE.out.ci.mix(GADMA_INFERENCE.out.bias)
        ch_full_fits  = GADMA_INFERENCE.out.full_fits
        ch_trees      = GADMA_INFERENCE.out.trees
        ch_versions   = ch_versions.mix(GADMA_INFERENCE.out.versions)
    }

    //
    // 2b. Haplotype checks: recent crashes and founding events from long identical stretches. No model, so every region
    //     that passed the QC is in, also those a refinement leaves out of the models
    //
    ch_haplotype = channel.value([])
    ch_hap_json  = channel.value([])
    if (!params.skip_haplotype_checks && !params.pilot) {
        HAPLOTYPE_CHECKS ( PREPARE_DATA.out.vcf, ch_popmap_qc )
        ch_hap_json  = HAPLOTYPE_CHECKS.out.json.first()
        ch_haplotype = HAPLOTYPE_CHECKS.out.json.mix(HAPLOTYPE_CHECKS.out.tsv, HAPLOTYPE_CHECKS.out.png).flatten().collect()
        ch_versions  = ch_versions.mix(HAPLOTYPE_CHECKS.out.versions)
    }

    //
    // 2c. DIYABC Random Forest (--demography diyabc): order of branching, arrivals and, if asked, the origin
    //
    ch_diyabc = channel.value([])
    if (use_diyabc) {
        DIYABC_INFERENCE ( PREPARE_DATA.out.vcf, ch_popmap_model, refining ? ch_popmap_qc : channel.value([]), ch_years, ch_hap_json )
        ch_diyabc   = DIYABC_INFERENCE.out.files.collect()
        ch_versions = ch_versions.mix(DIYABC_INFERENCE.out.versions)
    }

    //
    // 3. Geographic origin: psi/TDOA (needs polarised alleles) + diversity cline
    //
    ch_psi = channel.value([])
    ch_div = channel.value([])
    if (!params.skip_origin && !params.pilot) {
        ORIGIN_INFERENCE ( PREPARE_DATA.out.vcf, ch_popmap_model, ch_coords_model, ch_per_bp, ch_pop_region )
        ch_psi      = ORIGIN_INFERENCE.out.psi.ifEmpty([])
        ch_div      = ORIGIN_INFERENCE.out.diversity.ifEmpty([])
        ch_versions = ch_versions.mix(ORIGIN_INFERENCE.out.versions)
    }

    //
    // 3a. Old-specimen sensitivity: statistics with vs without specimens collected before --old_sample_year
    //
    ch_sens = channel.value([])
    if (has_years && !params.exclude_before && !params.pilot) {
        OLD_SAMPLE_SENSITIVITY (
            PREPARE_DATA.out.vcf, PREPARE_DATA.out.untrimmed, ch_popmap_qc,
            ch_years,
            params.sample_coords ? channel.fromPath(params.sample_coords, checkIfExists: true).first() : channel.value([])
        )
        ch_sens     = OLD_SAMPLE_SENSITIVITY.out.results.map { it[1] }
        ch_versions = ch_versions.mix(OLD_SAMPLE_SENSITIVITY.out.versions)
    }

    //
    // 3d. Temporal signal: does the derived-allele share rise with collection year? (rate per site per year,
    //     or an upper bound on it; the report dates splits with it when it is a clock, see --dating_rate)
    //
    ch_temporal = channel.value([])
    if (params.temporal_signal && has_years && !params.pilot) {
        if (params.ancestral in ['outgroup', 'aa']) {
            TEMPORAL_SIGNAL ( PREPARE_DATA.out.untrimmed, ch_popmap_qc, ch_years, ch_callable, ch_haploid,
                              refining ? ch_popmap_model : channel.value([]) )
            ch_temporal = TEMPORAL_SIGNAL.out.json
            ch_versions = ch_versions.mix(TEMPORAL_SIGNAL.out.versions)
        } else {
            log.warn "--temporal_signal needs polarised alleles (--outgroup_pop or --outgroup_genomes); skipped."
        }
    }

    //
    // 4. Report
    //
    REPORT (
        ch_summaries.collect().ifEmpty([]),
        ch_model_pngs.collect().ifEmpty([]),
        ch_psi,
        ch_div,
        PREPARE_DATA.out.qc.mix(ch_sens, ch_call_qc).flatten().collect().ifEmpty([]),
        ch_structure,
        ch_ci.collect().ifEmpty([]),
        ch_popmap_qc,
        ch_coords_model,
        ch_full_fits,
        ch_lineage,
        // Natural Earth shapefiles for the maps: compute nodes usually have no internet for cartopy to fetch them
        channel.value(file("${projectDir}/assets/natural_earth", checkIfExists: true)),
        ch_refine_table,
        ch_temporal,
        ch_trees.collect().ifEmpty([]),
        ch_haplotype,
        ch_diyabc
    )
    ch_versions = ch_versions.mix(REPORT.out.versions)
    // every versions.yml in one layout before it is read: "PROCESS": at column 0, one tool per line under it,
    // no heredoc end marker. A script's indentation (Nextflow strips it only when every line shares it) or a
    // multi-line helper's output (py_versions.py) must not make the file unreadable.
    ch_versions_clean = ch_versions
        .map { f -> normalisedVersions(f) }
        .unique()                                  // every task of a process writes the same text
        .collectFile { nt -> nt }

    //
    // 5. Excel workbook of all statistics + consolidated software versions
    //
    def run_info = groovy.json.JsonOutput.toJson([
        pipeline_version : workflow.manifest.version,
        nextflow_version : workflow.nextflow.version.toString(),
        run_name         : workflow.runName,
        start            : workflow.start.toString(),
        profile          : workflow.profile,
        container_engine : workflow.containerEngine ?: 'none',
        command_line     : workflow.commandLine,
        haploid_samples  : haploid_samples,
        params           : params.findAll { k, v -> !(k in ['help']) && !(v instanceof Map) }.collectEntries { k, v -> [k, v?.toString()] }
    ])
    ch_run_info = channel.of(run_info).collectFile(name: 'run_info.json')

    EXPORT_RESULTS (
        ch_versions_clean.collect(),
        ch_run_info,
        PREPARE_DATA.out.qc.mix(ch_sens, ch_call_qc).flatten().collect().ifEmpty([]),
        ch_psi,
        ch_div,
        ch_summaries.collect().ifEmpty([]),
        REPORT.out.tables.mix(REPORT.out.verdicts).collect(),
        ch_structure,
        ch_ci.collect().ifEmpty([]),
        ch_popmap_qc
    )

    //
    // 6. MultiQC: read QC (fastp, MarkDuplicates) on the reads route, software versions, run summary.
    //    The science report is REPORT's demorigin_report.html.
    //
    def ch_collated_versions = softwareVersionsToYAML(ch_versions_clean.map { f -> f.text })
        .collectFile(
            storeDir: "${outdir}/pipeline_info",
            name:  'demorigin_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        )
    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
    def ch_summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    def ch_multiqc_custom_methods_description = multiqc_methods_description
        ? file(multiqc_methods_description, checkIfExists: true)
        : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
    def ch_methods_description = channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))
    ch_multiqc_files = ch_multiqc_files.mix(ch_methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: true))

    MULTIQC (
        ch_multiqc_files.flatten().collect().map { files ->
            [
                [id: 'demorigin'],
                files,
                multiqc_config
                    ? file(multiqc_config, checkIfExists: true)
                    : file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true),
                multiqc_logo ? file(multiqc_logo, checkIfExists: true) : [],
                [],
                [],
            ]
        }
    )

    emit:
    report         = REPORT.out.html
    multiqc_report = MULTIQC.out.report.map { _meta, report -> [report] }.toList() // channel: /path/to/multiqc_report.html
}


/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Population selection
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// --populations: null (use every population), a comma-separated list, a file with one name per line, or a
// table (.csv / .tsv / whitespace) with a header holding 'population' and optionally include, latitude,
// longitude, role (ingroup | outgroup) and origin (yes | no). Returns [names: [...], table: [rows] or null].
def readPopulationSelection(spec) {
    if (!spec) return null
    def text = spec.toString()
    def f = file(text)
    if (!f.exists()) {
        if (text.contains('/') || text =~ /\.(csv|tsv|txt)$/) error "--populations ${text}: file not found"
        def names = text.split(',').collect { it.trim() }.findAll { it }
        return [names: names.unique(), table: null]
    }
    def lines = f.readLines().findAll { it.trim() && !it.trim().startsWith('#') }
    if (!lines) error "--populations ${text}: the file is empty"
    def sep = lines[0].contains('\t') ? /\t/ : (lines[0].contains(',') ? /,/ : /\s+/)
    def head = lines[0].trim().split(sep).collect { it.trim().toLowerCase() }
    def ip = popColumn(head, ['population', 'pop', 'name'])
    if (ip == null) {          // a plain list, one population per line
        return [names: lines.collect { it.trim().split(/[\s,]+/)[0] }.unique(), table: null]
    }
    def iinc = popColumn(head, ['include', 'use', 'selected'])
    def ilat = popColumn(head, ['latitude', 'lat'])
    def ilon = popColumn(head, ['longitude', 'lon', 'long', 'lng'])
    def irole = popColumn(head, ['role', 'type'])
    def iorig = popColumn(head, ['origin', 'origin_candidate'])
    def rows = lines.drop(1).collect { line ->
        def c = line.split(sep, -1).collect { it.trim() }
        def lat = tableCell(c, ilat)
        def lon = tableCell(c, ilon)
        def orig = tableCell(c, iorig)
        [population: tableCell(c, ip),
         include   : isYes(tableCell(c, iinc)),
         latitude  : lat ? (lat as double) : null,
         longitude : lon ? (lon as double) : null,
         role      : (tableCell(c, irole) ?: 'ingroup').toLowerCase(),
         origin    : orig ? isYes(orig) : false]
    }.findAll { it.population }
    def bad = rows.findAll { !(it.role in ['ingroup', 'outgroup']) }
    if (bad) error "--populations ${text}: role must be ingroup or outgroup (got '${bad[0].role}' for ${bad[0].population})"
    return [names: rows.findAll { it.include }.collect { it.population }.unique(), table: rows]
}

def popColumn(head, names) {
    return names.collect { n -> head.indexOf(n) }.find { i -> i >= 0 }
}

def tableCell(cells, i) {
    return (i != null && i < cells.size()) ? cells[i] : null
}

def isYes(v) {
    return v == null || v.toString().trim().toLowerCase() in ['', 'yes', 'y', 'true', 't', '1']
}

// --exclude_samples: null, a comma-separated list, or a file with one sample per line (first column)
def readSampleList(spec) {
    if (!spec) return []
    def f = file(spec.toString())
    if (f.exists()) {
        return f.readLines().findAll { it.trim() && !it.trim().startsWith('#') }
            .collect { it.trim().split(/[\s,]+/)[0] }.findAll { it && it.toLowerCase() != 'sample' }.unique()
    }
    return spec.toString().split(',').collect { it.trim() }.findAll { it }.unique()
}

// the table's outgroup and origin columns must agree with --outgroup_pop / --origin_pops, which every step
// reads; scripts/demorigin_setup.py sets both from the table
def checkPopulationTable(sel) {
    if (sel == null || sel.table == null) return
    def og = sel.table.findAll { it.role == 'outgroup' && it.include }.collect { it.population }
    if (og.size() > 1) error "The populations table marks ${og.size()} populations as outgroup (${og.join(', ')}); give one."
    if (og && params.outgroup_pop != og[0])
        error "The populations table marks ${og[0]} as the outgroup, but --outgroup_pop is " +
              "${params.outgroup_pop ?: 'not set'}. Add --outgroup_pop ${og[0]} (demorigin_setup.py does this for you)."
    if (!og && params.outgroup_pop && sel.table.any { it.population == params.outgroup_pop && it.role != 'outgroup' })
        error "--outgroup_pop ${params.outgroup_pop} is listed as an ingroup population in the populations table."
    def orig = sel.table.findAll { it.origin && it.include }.collect { it.population }.sort()
    def given = params.origin_pops ? params.origin_pops.toString().split(',').collect { it.trim() }.findAll { it }.sort() : []
    if (orig && orig != given)
        error "The populations table marks origin candidates ${orig.join(',')}, but --origin_pops is " +
              "${given ? given.join(',') : 'not set'}. Add --origin_pops '${orig.join(',')}'."
}

// population coordinates from the table (when --pop_coords is not given); null when there are none and the origin
// step, the only one that needs them, is off
def coordsFromTable(sel) {
    def needed = !params.skip_origin && !params.pilot
    if (sel == null || sel.table == null || !sel.table.any { it.latitude != null || it.longitude != null }) {
        if (needed)
            error "The origin step needs a location for every population: give --pop_coords (population,latitude,longitude), or a --populations\n" +
                  "table with latitude and longitude columns. For data without coordinates, turn that step off with --skip_origin."
        return null
    }
    def ing = sel.table.findAll { it.include && it.role == 'ingroup' }
    def missing = ing.findAll { it.latitude == null || it.longitude == null }.collect { it.population }
    if (missing) error "The populations table has no latitude/longitude for: ${missing.join(', ')} (or give --pop_coords)."
    return (['population,latitude,longitude'] + ing.collect { "${it.population},${it.latitude},${it.longitude}" }).join('\n') + '\n'
}

// [sample, population] pairs of a popmap file (a header line 'sample population' is skipped)
def popmapEntries(path) {
    return file(path, checkIfExists: true).readLines().findAll { it.trim() && !it.trim().startsWith('#') }
        .collect { it.trim().split(/\s+/) }.findAll { it.size() >= 2 }.collect { [it[0], it[1]] }
        .findAll { !(it[1].toLowerCase() == 'population' && it[0].toLowerCase() in ['sample', 'sample_id', 'sample_name', 'id', 'individual']) }
}

// ingroup populations without coordinates are left out of the origin search: say so, since a misspelt name in the
// coordinates looks the same
def checkCoordinates(List sample_pop, sel) {
    def pops = sample_pop.collect { it[1] }.unique().findAll { it != params.outgroup_pop?.toString() }
    def have = params.pop_coords
        ? file(params.pop_coords, checkIfExists: true).readLines().drop(1).findAll { it.trim() }.collect { it.split(',')[0].replace('"', '').trim() }
        : sel.table.findAll { it.latitude != null }.collect { it.population }
    def without = pops.findAll { !(it in have) }
    if (without.size() == pops.size())
        error "None of the populations (${pops.join(', ')}) has coordinates; --pop_coords names ${have.take(10).join(', ') ?: 'none'}."
    if (without)
        log.warn "No coordinates for ${without.join(', ')}: left out of the search for the geographic origin" +
                 (have.any { !(it in pops) && it != params.outgroup_pop?.toString() }
                    ? " (the coordinates also name ${have.findAll { !(it in pops) && it != params.outgroup_pop?.toString() }.take(10).join(', ')}, which no sample has: misspelt?)" : ".")
}

// The files that hold GADMA's models (demes) take only names like PopA or Pop_2, and a fit whose model cannot be written is
// lost after days, so other names stop the run at the start
def checkNames(List names, String where) {
    def bad = names.findAll { it && !(it ==~ /[A-Za-z][A-Za-z0-9_]*/) }
    if (bad)
        error "Population name(s) in ${where} that cannot be used: ${bad.collect { "'" + it + "'" }.join(', ')}. Use letters, digits and _ only,\n" +
              "starting with a letter (for example ${bad.take(3).collect { n -> "'${n}' -> '${usableName(n)}'" }.join(', ')}), and rename them in every table and option that has them."
}

def usableName(String n) {
    def s = n.replaceAll(/[^A-Za-z0-9_]+/, '_').replaceAll(/^_+|_+$/, '')
    return s ==~ /[A-Za-z].*/ ? s : 'pop' + s
}

// Population names end up in file names, model parameters and trees, so they are checked once, before anything runs;
// so are a sample listed twice with different populations and an --outgroup_pop that no sample has
def checkPopulationNames(List sample_pop) {
    def names = sample_pop.collect { it[1] }.unique()
    checkNames(names, "the popmap or samplesheet")
    def twice = sample_pop.groupBy { it[0] }.findAll { _s, r -> r.collect { it[1] }.unique().size() > 1 }
    if (twice)
        error "Sample(s) listed with more than one population: " +
              twice.collect { s, r -> "${s} (${r.collect { it[1] }.unique().join(', ')})" }.take(10).join('; ')
    if (params.outgroup_pop && names && !(params.outgroup_pop.toString() in names))
        error "--outgroup_pop ${params.outgroup_pop}: no sample has this population. Populations: ${names.sort(false).join(', ')}"
    if (names.findAll { it != params.outgroup_pop?.toString() }.size() < 2)
        error "At least 2 ingroup populations are needed; found ${names.findAll { it != params.outgroup_pop?.toString() }.join(', ') ?: 'none'}."
}

// keep entries ([sample, population, ...]) of selected populations (plus the outgroup), minus excluded samples;
// stop on population or sample names the input does not have (misspellings would otherwise drop data silently)
def selectEntries(entries, sel, excluded, what) {
    def present = entries.collect { it[1] }.unique()
    def samples = entries.collect { it[0] }.unique()
    def og = params.outgroup_pop
    if (sel != null) {
        def unknown = sel.names.findAll { !(it in present) }
        if (unknown)
            error "--populations names ${unknown.join(', ')}, which no sample has. Populations in the ${what ?: 'popmap'}: ${present.sort().join(', ')}"
    }
    def nosuch = excluded.findAll { !(it in samples) }
    if (nosuch) log.warn "--exclude_samples lists samples that are not in the ${what ?: 'popmap'} (ignored): ${nosuch.join(', ')}"
    def keep = entries.findAll { e -> (sel == null || e[1] in sel.names || e[1] == og) && !(e[0] in excluded) }
    def ing = keep.collect { it[1] }.unique().findAll { it != og }
    if (ing.size() < 2) error "Population selection leaves ${ing.size()} ingroup population(s) (${ing.join(', ')}); at least 2 are needed."
    if (what) {   // report once, from the input that defines the samples
        def dropped = present.findAll { !(it in ing) && it != og }
        log.info "Populations analysed (${ing.size()}): ${ing.join(', ')}" +
                 (dropped ? "; not used: ${dropped.join(', ')}" : '') +
                 (excluded ? "; samples excluded: ${excluded.findAll { it in samples }.size()}" : '')
    }
    return keep
}

// the text of a popmap with only the selected populations and samples
def selectedPopmapText(path, sel, excluded) {
    def keep = selectEntries(popmapEntries(path), sel, excluded, params.input ? null : 'popmap')
    return keep.collect { "${it[0]}\t${it[1]}" }.join('\n') + '\n'
}

/*
 * --refine_populations: off (default), auto (refine from this run's introductions and sample QC), a previous
 * run's results folder (refine from its introductions and QC), or a samples table of refine_populations.py
 * (used as it is). --population_refinement <table> is the older name of the last.
 */
def refinementMode() {
    def v = params.refine_populations
    def old = params.population_refinement
    if (old) {
        if (v && !(v.toString() in ['off', 'false']) && v.toString() != old.toString())
            error "Give --refine_populations or --population_refinement (its older name), not both."
        log.warn "--population_refinement is the older name of --refine_populations <samples table>; it still works."
        v = old
    }
    if (v == null || v == false || v.toString() in ['off', 'false', '']) return [ mode: 'off', path: null ]
    if (v.toString() == 'auto') return [ mode: 'auto', path: null ]
    def f = file(v.toString())
    if (!f.exists())
        error "--refine_populations ${v}: no such folder or file. Give off, auto, a previous run's results folder " +
              "(its --outdir) or a samples table written by refine_populations.py."
    return [ mode: f.isDirectory() ? 'run' : 'table', path: f.toString() ]
}

/*
 * The files of a finished run that the refinement reads: the first match of each name under its folder.
 * introductions_regions.tsv is needed (the run must have run the structure and introductions steps).
 */
def previousRunFiles(String dir, List names) {
    def found = names.collect { n ->
        // not inside a Nextflow work folder below the run folder (its copies may be partial or stale)
        def hits = files("${dir}/**/${n}").findAll { !(it.toString().substring(dir.length()) =~ /(^|\/)work\//) }
            .sort { it.toString() }
        hits ? hits[0] : null
    }.findAll { it }
    if (!found.any { it.name == 'introductions_regions.tsv' })
        error "--refine_populations ${dir}: no introductions_regions.tsv in that folder. Point to the --outdir of a run " +
              "that ran the structure and introductions steps (no --pilot, --skip_structure or --skip_introductions), " +
              "or give the samples table of an earlier refinement."
    if (!found.any { it.name == 'sample_qc.tsv' })
        log.warn "--refine_populations ${dir}: no sample_qc.tsv there; related samples and the run's QC removals are not used."
    log.info "Population refinement from the run in ${dir}: ${found.collect { it.name }.join(', ')}"
    return found
}

/*
 * Check a refinement against this run: samples it lacks or adds, and (for a table, whose coordinates the user
 * gives) population names that --pop_sets, --origin_pops or the coordinates do not know.
 */
def checkRefinement(Map refine, List sample_pop, popsel, label) {
    def run_samples = sample_pop.collect { it[0] }
    def unknown_r = refine.keySet().findAll { !(it in run_samples) }.sort()
    if (unknown_r)
        log.warn "The population refinement lists ${unknown_r.size()} sample(s) this run does not have (ignored): ${unknown_r.take(8).join(', ')}${unknown_r.size() > 8 ? ', ...' : ''}"
    def missing_r = run_samples.findAll { !refine.containsKey(it) }.sort()
    if (missing_r)
        log.warn "The population refinement has no row for ${missing_r.size()} sample(s); they keep their population: ${missing_r.take(8).join(', ')}${missing_r.size() > 8 ? ', ...' : ''}"
    def model_pop_names = modelPopNames(sample_pop, refine)
    checkNames(model_pop_names, "the population refinement")
    def n_moved = sample_pop.count { sp -> refine.containsKey(sp[0]) && refine[sp[0]] && refine[sp[0]] != sp[1] }
    def n_out = sample_pop.count { sp -> refine.containsKey(sp[0]) && !refine[sp[0]] }
    log.info "Population refinement${label ? " (${label})" : ''}: ${n_moved} sample(s) in new populations, " +
             "${n_out} left out of the population models; models use ${model_pop_names.findAll { it != params.outgroup_pop }.join(', ')}"
    def hint = " The population refinement changed the population names (see refinement/refined.md, or the table's .md): use --pop_sets auto or the new names."
    if (params.pop_sets && params.pop_sets.toString() != 'auto') {
        def named = params.pop_sets.toString().split(';').collectMany { it.split(',').collect { p -> p.trim() } }.unique()
        def gone = named.findAll { !(it in model_pop_names) }
        if (gone) error "--pop_sets names population(s) not in the refined populations: ${gone.join(', ')}." + hint
    }
    if (params.origin_pops) {
        def gone = params.origin_pops.toString().split(',').collect { it.trim() }.findAll { !(it in model_pop_names) }
        if (gone) error "--origin_pops names population(s) not in the refined populations: ${gone.join(', ')}." + hint
    }
    if (label && !params.skip_origin) {
        def have = params.pop_coords
            ? file(params.pop_coords).readLines().drop(1).collect { it.split(',')[0].trim() }
            : (popsel?.table ?: []).findAll { it.latitude != null }.collect { it.population }
        def nocoord = model_pop_names.findAll { it != params.outgroup_pop && !(it in have) }
        if (nocoord) error "--pop_coords has no coordinates for the refined population(s) ${nocoord.join(', ')}: " +
                           "use the _pop_coords.csv that refine_populations.py wrote (or --refine_populations auto, " +
                           "which works them out itself)."
    }
    return true
}

// DIYABC's population names must exist in the populations the models use (a scenarios file is checked when it is read)
def checkDiyabcPopulations(List names) {
    if (params.diyabc_scenarios) return
    def asked = [ params.diyabc_source.toString() ] + params.diyabc_regions.toString().split(',').collect { it.trim() }.findAll { it }
    def gone = asked.findAll { !(it in names) }
    if (gone) error "--diyabc_source / --diyabc_regions name population(s) this run does not have: ${gone.join(', ')}. " +
                    "It has ${names.unique(false).findAll { it != params.outgroup_pop }.join(', ')}."
}

// the populations of the models under a refinement ('' = left out)
def modelPopNames(List sample_pop, Map refine) {
    return sample_pop.collect { sp -> refine.containsKey(sp[0]) ? refine[sp[0]] : sp[1] }.findAll { it }.unique()
}

// the populations of names (kept in their order) that still have samples in the popmap pm
def presentPops(List names, pm) {
    def have = popmapEntries(pm).collect { it[1] }.unique()
    def gone = names.findAll { !(it in have) }
    if (gone)
        log.warn "No sample of ${gone.join(', ')} passed the QC: left out of the population models"
    return names.findAll { it in have }
}

// the popmap text with the refinement applied: relabelled samples, left-out samples dropped
def refinedPopmapText(pm, Map refine) {
    return pm.readLines().findAll { it.trim() && !it.startsWith('#') }.collect { l ->
        def f = l.trim().split(/\s+/)
        def np = refine.containsKey(f[0]) ? refine[f[0]] : f[1]
        np ? "${f[0]}\t${np}" : null
    }.findAll { it }.join('\n') + '\n'
}

// the given population coordinates plus the refined populations' (the refined ones win)
def mergedCoordsText(given, refined) {
    def rows = [:]
    [given, refined].each { f ->
        f.readLines().drop(1).findAll { it.trim() }.each { l -> rows[l.split(',')[0].trim()] = l.trim() }
    }
    return (['population,latitude,longitude'] + rows.values()).join('\n') + '\n'
}

/*
 * A refinement's samples table: sample -> refined population ('' = left out of the population models), from
 * refine_populations.py (columns sample, new_population; tab-separated, header row).
 */
def readRefinement(String path) {
    def lines = file(path, checkIfExists: true).readLines().findAll { it.trim() && !it.startsWith('#') }
    if (!lines) error "The population refinement table ${path} is empty"
    def head = lines[0].split('\t', -1).collect { it.trim() }
    def iS = head.indexOf('sample')
    def iN = head.indexOf('new_population')
    if (iS < 0 || iN < 0)
        error "The population refinement table ${path} needs the columns sample and new_population (the _samples.tsv of refine_populations.py)"
    return lines.drop(1).collect { it.split('\t', -1) }.findAll { it.size() > Math.max(iS, iN) }
        .collectEntries { r -> [ r[iS].trim(), r[iN].trim() ] }
}

/*
 * A versions.yml rewritten in the nf-core layout, as [ file name, text ] for collectFile: the process key at
 * column 0, each "tool: version" indented under it; blank lines and a leaked END_VERSIONS line dropped.
 * The name is taken from the process, so each process keeps one file.
 */
def normalisedVersions(f) {
    def lines = f.text.readLines().collect { it.trim() }.findAll { it && it != 'END_VERSIONS' }
    if (!lines) return [ "empty.versions.yml", "" ]
    def key = lines[0]
    def name = key.replaceAll(/[^A-Za-z0-9_.-]/, '_').replaceAll(/_+/, '_') + '.versions.yml'
    return [ name, ([ key ] + lines.drop(1).collect { "    ${it}" }).join('\n') + '\n' ]
}
