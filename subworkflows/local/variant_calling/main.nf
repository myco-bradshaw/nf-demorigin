include { samplesheetToList } from 'plugin/nf-schema'
include { PREPARE_REFERENCE } from '../../../modules/local/prepare_reference/main'
include { FASTP                    } from '../../../modules/nf-core/fastp/main'
include { FASTP as FASTP_MERGE     } from '../../../modules/nf-core/fastp/main'
include { SAMTOOLS_STATS           } from '../../../modules/nf-core/samtools/stats/main'
include { versionTuplesToYaml      } from '../utils_nfcore_demorigin_pipeline'
include { BWAMEM2_MEM       } from '../../../modules/local/bwamem2_mem/main'
include { BAM_READGROUPS    } from '../../../modules/local/bam_readgroups/main'
include { MARKDUPLICATES    } from '../../../modules/local/markduplicates/main'
include { DAMAGE_MASK       } from '../../../modules/local/damage_mask/main'
include { BAM_QC            } from '../../../modules/local/bam_qc/main'
include { HAPLOTYPECALLER   } from '../../../modules/local/haplotypecaller/main'
include { GVCF_PREPARE      } from '../../../modules/local/gvcf_prepare/main'
include { JOINT_GENOTYPING  } from '../../../modules/local/joint_genotyping/main'
include { MAPPING_SUMMARY   } from '../../../modules/local/mapping_summary/main'

/*
 * Samplesheet (--input) -> one row map per sequencing unit:
 *   [id, population, historical, year, library, unit, n_units, fastq_1, fastq_2, bam, gvcf]
 * Rows with the same sample are its units (lanes/libraries/BAMs) and are merged before duplicate
 * marking; units with the same library are de-duplicated as one library (blank library = one library
 * for the whole sample, i.e. several lanes of one library). A gvcf row (an existing per-sample GVCF)
 * must be the sample's only row; it skips straight to joint genotyping.
 * is_historical blank -> year < --old_sample_year (no year -> not historical).
 * Parsed when the workflow is built, so the popmap and sample years are known up front.
 */
def parseSamplesheet(path) {
    def raw = samplesheetToList(path, "${projectDir}/assets/schema_input.json")
    def val = { x -> (x instanceof List && x.isEmpty()) || x == null || x.toString().trim() == '' ? null : x }
    // names as they are written: the validated list turns number-like ones into numbers (12E4 -> 1.2E+5, 1.10 -> 1.1)
    def names = path.toString() ==~ /(?i).*\.(csv|tsv|txt)$/
        ? file(path).splitCsv(header: true, strip: true, quote: '"', sep: path.toString() ==~ /(?i).*\.csv$/ ? ',' : '\t')
        : []
    def text = { i, col, x -> names.size() == raw.size() && names[i][col] ? names[i][col].toString() : x?.toString() }
    // relative paths are taken relative to the samplesheet, so a sheet and its reads can move together
    def base = file(path).toAbsolutePath().parent
    def res = { x, i, s ->
        if (!x) return null
        def str = x.toString()
        def f = (str.startsWith('/') || str ==~ /^[A-Za-z][A-Za-z0-9+.-]*:\/\/.*/) ? file(str) : file(base.resolve(str).toString())
        if (!f.exists()) error "samplesheet row ${i + 2} (${s}): file not found: ${str} (looked for ${f})"
        f
    }
    def rows = raw.withIndex().collect { r, i ->
        def (sample, pop, fq1, fq2, bam, hist, year, lib, gvcf, pl) = (r + [null] * 10).take(10).collect { val.call(it) }
        sample = text.call(i, 'sample', sample)
        pop    = text.call(i, 'population', pop)
        lib    = text.call(i, 'library', lib)
        fq1 = res.call(fq1, i, sample)
        fq2 = res.call(fq2, i, sample)
        bam = res.call(bam, i, sample)
        gvcf = res.call(gvcf, i, sample)
        def n_inputs = [fq1, bam, gvcf].count { it }
        if (n_inputs == 0) error "samplesheet row ${i + 2} (${sample}): give fastq_1 (and fastq_2), bam, or gvcf"
        if (n_inputs > 1)  error "samplesheet row ${i + 2} (${sample}): give one of FASTQ, bam or gvcf per row (use separate rows for separate units)"
        if (fq2 && !fq1)   error "samplesheet row ${i + 2} (${sample}): fastq_2 without fastq_1"
        def y = (year != null && year.toString() ==~ /\d{4}/) ? (year.toString() as int) : null
        def h = hist != null ? (hist.toString().toLowerCase() == 'true') : null
        def ploidy = pl == null ? null : (pl.toString().toLowerCase() in ['haploid', '1'] ? 1 : 2)
        [id: sample, population: pop, historical_given: h, year: y, library: lib ? lib.toString() : null,
         fastq_1: fq1, fastq_2: fq2, bam: bam, gvcf: gvcf, ploidy_given: ploidy]
    }
    // year and historical status belong to the sample: a value on any of its rows applies to all of them
    def sample_year = [:]
    def sample_hist = [:]
    def sample_ploidy = [:]
    def global_ploidy = params.ploidy in ['haploid', '1'] ? 1 : 2
    rows.groupBy { it.id }.each { s, us ->
        if (us*.population.unique().size() > 1) error "sample ${s}: rows give different populations (${us*.population.unique().join(', ')})"
        def ys = us*.year.findAll { it != null }.unique()
        if (ys.size() > 1) error "sample ${s}: rows give different years (${ys.join(', ')})"
        def hs = us*.historical_given.findAll { it != null }.unique()
        if (hs.size() > 1) error "sample ${s}: rows disagree on is_historical"
        def ps = us*.ploidy_given.findAll { it != null }.unique()
        if (ps.size() > 1) error "sample ${s}: rows disagree on ploidy"
        if (ps && ps[0] == 2 && global_ploidy == 1)
            error "sample ${s}: ploidy diploid but --ploidy haploid makes every sample haploid; leave --ploidy at auto/diploid and mark the haploid samples instead"
        sample_ploidy[s] = ps ? ps[0] : global_ploidy
        sample_year[s] = ys ? ys[0] : null
        sample_hist[s] = hs ? hs[0] : (sample_year[s] != null && sample_year[s] < (params.old_sample_year as int))
    }
    rows = rows.collect { r -> r + [historical: sample_hist[r.id], year: sample_year[r.id], ploidy: sample_ploidy[r.id]] }
    rows.groupBy { it.id }.each { s, us ->
        if (us.any { it.gvcf } && us.size() > 1) error "sample ${s}: a gvcf row must be the sample's only row"
        if (us.any { it.gvcf } && us[0].ploidy == 1 && global_ploidy != 1)
            log.warn "sample ${s}: haploid sample given as a GVCF — it must have been called with --sample-ploidy 1 (its genotypes are made haploid after joint genotyping either way)"
        if (us.any { it.gvcf } && us[0].historical)
            log.warn "sample ${s}: historical sample given as a GVCF — read-end damage masking cannot be applied; " +
                     "make sure the GVCF was called from damage-masked or rescaled reads"
    }
    def n_units = rows.countBy { it.id }
    def n_fq    = rows.findAll { it.fastq_1 }.countBy { it.id }
    // unit number = position among the sample's rows (1, 2, ...), in samplesheet order
    rows.withIndex().collect { r, i ->
        def u = rows.take(i + 1).count { it.id == r.id }
        r + [unit: u, n_units: n_units[r.id], n_fq: n_fq[r.id] ?: 0, library: r.library ?: r.id, library_given: r.library != null]
    }
}

workflow VARIANT_CALLING {
    take:
    rows        // list of row maps from parseSamplesheet()

    main:
    ch_versions = channel.empty()

    PREPARE_REFERENCE ( file(params.reference, checkIfExists: true) )
    ch_ref = PREPARE_REFERENCE.out.ref     // value channel (single reference)
    ch_versions = ch_versions.mix(PREPARE_REFERENCE.out.versions)

    def sampleMeta = { r -> [id: r.id, population: r.population, historical: r.historical, year: r.year, ploidy: r.ploidy] }
    def unitMeta   = { r -> sampleMeta.call(r) + [unit: r.unit, n_units: r.n_units, n_fq: r.n_fq, library: r.library, library_given: r.library_given] }
    def fq_samples = rows.findAll { it.fastq_1 }.collect { it.id }.toSet()
    ch_units = channel.fromList(rows)

    // reads: trim (merge overlapping pairs of historical specimens), map with bwa-mem2
    ch_fastq = ch_units.filter { it.fastq_1 }.map { r ->
        def reads = [ r.fastq_1 ] + (r.fastq_2 ? [ r.fastq_2 ] : [])
        [ unitMeta.call(r) + [single_end: !r.fastq_2], reads ]
    }
    // nf-core fastp; historical paired-end units also merge their overlapping pairs (FASTP_MERGE): museum DNA
    // fragments are short, so merging recovers each molecule once, with both of its (damage-prone) ends
    ch_fastq_by = ch_fastq.branch { meta, reads ->
        merge: meta.historical && !meta.single_end
        plain: true
    }
    FASTP       ( ch_fastq_by.plain.map { meta, reads -> [ meta, reads, [] ] }, false, false, false )
    FASTP_MERGE ( ch_fastq_by.merge.map { meta, reads -> [ meta, reads, [] ] }, false, false, true )
    ch_fastp_reads = FASTP.out.reads.map { meta, reads -> [ meta, file("${projectDir}/assets/empty.fastq.gz"), reads ] }
        .mix(FASTP_MERGE.out.reads.join(FASTP_MERGE.out.reads_merged).map { meta, reads, merged -> [ meta, merged, reads ] })
    ch_fastp_json_all = FASTP.out.json.mix(FASTP_MERGE.out.json)
    BWAMEM2_MEM ( ch_fastp_reads, ch_ref )
    ch_versions = ch_versions.mix(
        versionTuplesToYaml(FASTP.out.versions_fastp.mix(FASTP_MERGE.out.versions_fastp)),
        BWAMEM2_MEM.out.versions.first())

    // aligned input: keep alignments, rewrite read groups to the samplesheet sample/library
    ch_inbam = ch_units.filter { it.bam }.map { r -> [ unitMeta.call(r), r.bam ] }
    BAM_READGROUPS ( ch_inbam, ch_ref )
    ch_versions = ch_versions.mix(BAM_READGROUPS.out.versions.first())

    // all units of a sample -> one duplicate-marked BAM (emitted as soon as the sample's last unit is done);
    // MarkDuplicates compares reads only within a library (read-group LB)
    ch_by_sample = BWAMEM2_MEM.out.bam.mix(BAM_READGROUPS.out.bam)
        .map { meta, bam -> [ groupKey(meta.subMap(['id', 'population', 'historical', 'year', 'ploidy']), meta.n_units), bam ] }
        .groupTuple()
        .map { key, bams -> [ key.getGroupTarget(), bams.sort { it.name } ] }
    MARKDUPLICATES ( ch_by_sample )
    ch_versions = ch_versions.mix(MARKDUPLICATES.out.versions.first())

    // QC on the unmasked BAM (so damage is measured), with the sample's trimming reports;
    // it also decides each sample's read-end mask from its own damage profile (--damage_mask_bp auto)
    // A sample's trimming reports are grouped as soon as all of its FASTQ units are trimmed (count known
    // from the samplesheet), so its QC and calling do not wait for every other sample's trimming.
    ch_fastp_json = ch_fastp_json_all
        .map { meta, js -> [ groupKey(meta.id, meta.n_fq), js ] }
        .groupTuple()
        .map { key, js -> [ key.getGroupTarget(), js ] }
    ch_md_qc = MARKDUPLICATES.out.bam.map { meta, bam, bai -> [ meta.id, meta, bam, bai ] }
        .join(MARKDUPLICATES.out.dedup.map { meta, js -> [ meta.id, js ] })
        .branch { id, meta, bam, bai, dd ->
            fq:  id in fq_samples
            bam: true
        }
    SAMTOOLS_STATS ( MARKDUPLICATES.out.bam, [ [:], [], [] ] )
    ch_versions = ch_versions.mix(versionTuplesToYaml(SAMTOOLS_STATS.out.versions_samtools))
    ch_stats = SAMTOOLS_STATS.out.stats.map { meta, st -> [ meta.id, st ] }
    ch_qc_in = ch_md_qc.fq.join(ch_fastp_json)
        .map { id, meta, bam, bai, dd, js -> [ id, meta, bam, bai, js, dd ] }
        .mix(ch_md_qc.bam.map { id, meta, bam, bai, dd -> [ id, meta, bam, bai, [], dd ] })
        .join(ch_stats)
        .map { id, meta, bam, bai, js, dd, st -> [ meta, bam, bai, js, dd, st ] }
    BAM_QC ( ch_qc_in, ch_ref )
    ch_versions = ch_versions.mix(BAM_QC.out.versions.first())
    MAPPING_SUMMARY ( BAM_QC.out.json.map { meta, js -> js }.collect() )
    ch_versions = ch_versions.mix(MAPPING_SUMMARY.out.versions)

    // mask damage-prone read ends where the sample's measured damage (or, with a fixed
    // --damage_mask_bp, its historical status) calls for it
    ch_md = MARKDUPLICATES.out.bam.map { meta, bam, bai -> [ meta.id, meta, bam, bai ] }
        .join(BAM_QC.out.json.map { meta, js -> [ meta.id, (new groovy.json.JsonSlurper().parseText(js.text).mask_bp ?: 0) as int ] })
        .map { id, meta, bam, bai, n -> [ meta + [mask_bp: n], bam, bai ] }
        .branch { meta, bam, bai ->
            mask: meta.mask_bp > 0
            keep: true
        }
    DAMAGE_MASK ( ch_md.mask, ch_ref )
    ch_versions = ch_versions.mix(DAMAGE_MASK.out.versions.first())

    HAPLOTYPECALLER ( ch_md.keep.mix(DAMAGE_MASK.out.bam).map { meta, bam, bai -> [ meta.subMap(['id', 'population', 'historical', 'year', 'ploidy']), bam, bai ] }, ch_ref )
    ch_versions = ch_versions.mix(HAPLOTYPECALLER.out.versions.first())

    // existing GVCFs (gvcf column): indexed if needed, then joint-genotyped with the new ones
    ch_ingvcf = ch_units.filter { it.gvcf }.map { r ->
        def tbi = file("${r.gvcf}.tbi")
        [ sampleMeta.call(r), r.gvcf, tbi.exists() ? tbi : [] ]
    }
    GVCF_PREPARE ( ch_ingvcf, ch_ref )
    ch_versions = ch_versions.mix(GVCF_PREPARE.out.versions.first())
    ch_gvcfs = HAPLOTYPECALLER.out.gvcf.mix(GVCF_PREPARE.out.gvcf)

    JOINT_GENOTYPING (
        ch_gvcfs
            .toSortedList { a, b -> a[0].id <=> b[0].id }
            // flatMap: a queue (not value) channel, so the VCF flows downstream exactly as a --vcf input does
            .flatMap { l -> [ [ l.collect { it[0].id }, l.collect { it[1] }, l.collect { it[2] } ] ] },
        ch_ref
    )
    ch_versions = ch_versions.mix(JOINT_GENOTYPING.out.versions)

    emit:
    vcf      = JOINT_GENOTYPING.out.vcf                                       // [ meta, vcf.gz ]
    gvcfs    = ch_gvcfs                                                       // [ meta, g.vcf.gz, tbi ] per sample
    ref      = ch_ref
    qc       = MAPPING_SUMMARY.out.tsv.mix(MAPPING_SUMMARY.out.json, MAPPING_SUMMARY.out.png.flatten())
    mapping  = MAPPING_SUMMARY.out.tsv
    multiqc  = ch_fastp_json_all.map { it[1] }.mix(MARKDUPLICATES.out.metrics.map { it[1] }, SAMTOOLS_STATS.out.stats.map { it[1] })   // for MultiQC
    versions = ch_versions
}
