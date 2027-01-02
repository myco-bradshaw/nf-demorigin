include { VCF_SITE_FILTER } from '../../../modules/local/vcf_site_filter/main'
include { VCF_SAMPLE_QC   } from '../../../modules/local/vcf_sample_qc/main'
include { BCFTOOLS_FILTER } from '../../../modules/local/bcftools_filter/main'
include { BCFTOOLS_STATS  } from '../../../modules/nf-core/bcftools/stats/main'
include { versionTuplesToYaml } from '../utils_nfcore_demorigin_pipeline'
include { OUTGROUP_ALIGN     } from '../../../modules/local/outgroup_align/main'
include { ANNOTATE_ANCESTRAL } from '../../../modules/local/annotate_ancestral/main'
include { CLONALITY          } from '../../../modules/local/clonality/main'
include { MIXTURE_QC         } from '../../../modules/local/mixture_qc/main'

/*
 * Raw VCF -> analysis-ready VCF
 *   0. (optional) OUTGROUP_ALIGN + ANNOTATE_ANCESTRAL: align outgroup genome(s)/reads to the
 *      reference and write INFO/AA for every SNP (no variant recalling needed)
 *   1. VCF_SITE_FILTER : SnpGap, biallelic SNPs, QUAL/GATK hard filters, max depth,
 *                        genotype masking (FMT/DP, GQ), haploid het masking
 *   2. MIXTURE_QC      : samples holding DNA of more than one individual (read counts)
 *      VCF_SAMPLE_QC   : popmap reconciliation, sample missingness, mixed samples (--exclude_mixed), clone correction,
 *                        relatives, mislabel check, PCA  -> keep list + cleaned popmap
 *   3. BCFTOOLS_FILTER : subset to kept samples, drop monomorphic sites,
 *                        site missingness, LD thinning
 * With --skip_qc, only step 3 runs (for VCFs you have already filtered).
 */
workflow PREPARE_DATA {
    take:
    ch_vcf      // [ meta, vcf ]
    ch_popmap   // path (value channel)
    ch_years    // sample,year table (value channel; [] if none)
    ch_sample_callable  // per-sample callable bp json (value channel; [] if none) for the mixture check
    ch_haploid  // haploid sample names, one per line (value channel; [] if none): their genotypes become haploid

    main:
    ch_versions = channel.empty()
    ch_qc       = channel.empty()

    if (params.outgroup_genomes) {
        if (!params.reference) error "--outgroup_genomes needs --reference (the FASTA your VCF was called against)"
        ch_ref = channel.fromPath(params.reference, checkIfExists: true).first()
        ch_og = channel.fromPath(params.outgroup_genomes, checkIfExists: true)
            .splitCsv(header: true)
            .map { row ->
                if (!(row.type in ['assembly', 'reads', 'bam'])) error "outgroup type must be assembly, reads or bam (got '${row.type}' for ${row.name})"
                def files = [ file(row.file_1, checkIfExists: true) ] + (row.file_2 ? [ file(row.file_2, checkIfExists: true) ] : [])
                [ [ id: row.name, type: row.type ], files ]
            }
        OUTGROUP_ALIGN ( ch_og, ch_ref )
        ch_versions = ch_versions.mix(OUTGROUP_ALIGN.out.versions.first())
        ch_aln = OUTGROUP_ALIGN.out.bam.toSortedList { a, b -> a[0].id <=> b[0].id }
        ANNOTATE_ANCESTRAL (
            ch_vcf,
            ch_ref,
            ch_aln.map { l -> l.collect { "${it[0].id}:${it[0].type}".toString() } },
            ch_aln.map { l -> l.collect { it[1] } },
            ch_aln.map { l -> l.collect { it[2] } }
        )
        ch_versions = ch_versions.mix(ANNOTATE_ANCESTRAL.out.versions)
        ch_qc  = ch_qc.mix(ANNOTATE_ANCESTRAL.out.summary.flatten(), OUTGROUP_ALIGN.out.flagstat)
        ch_vcf = ANNOTATE_ANCESTRAL.out.vcf
    }

    if (params.skip_qc && params.exclude_mixed)
        log.warn "--exclude_mixed needs the sample QC; with --skip_qc mixed samples are only reported"
    ch_site_summary = channel.value([])
    ch_mixture      = channel.value([])
    if (params.skip_qc) {
        ch_untrimmed = ch_vcf.map { it[1] }
        BCFTOOLS_FILTER ( ch_vcf.map { meta, vcf -> [ meta, vcf, [] ] }, ch_popmap, ch_haploid )
        ch_popmap_out = ch_popmap
    } else {
        VCF_SITE_FILTER ( ch_vcf, ch_haploid )
        ch_versions = ch_versions.mix(VCF_SITE_FILTER.out.versions)
        ch_untrimmed = VCF_SITE_FILTER.out.vcf.map { meta, vcf, csi -> vcf }
        ch_site_summary = VCF_SITE_FILTER.out.summary.first()

        // mixed/contaminated samples: looked for first, because DNA of two individuals looks related to both, and the check for
        // relatives would remove good samples for their likeness to a mixed one. --exclude_mixed takes them out of this run's
        // analyses (otherwise reported only)
        if (!params.skip_genotype_qc) {
            MIXTURE_QC ( VCF_SITE_FILTER.out.vcf.map { meta, vcf, csi -> [ meta, vcf ] }, ch_popmap, ch_sample_callable, ch_years )
            ch_versions = ch_versions.mix(MIXTURE_QC.out.versions)
            ch_qc       = ch_qc.mix(MIXTURE_QC.out.json, MIXTURE_QC.out.tsv)
            ch_mixture  = MIXTURE_QC.out.json.first()
        } else if (params.exclude_mixed) {
            log.warn "--exclude_mixed has no effect with --skip_genotype_qc"
        }
        VCF_SAMPLE_QC ( VCF_SITE_FILTER.out.vcf, VCF_SITE_FILTER.out.stats, ch_popmap, ch_years, ch_mixture )
        ch_versions = ch_versions.mix(VCF_SAMPLE_QC.out.versions)
        ch_pm_qc    = VCF_SAMPLE_QC.out.popmap.first()
        BCFTOOLS_FILTER (
            VCF_SITE_FILTER.out.vcf
                .map { meta, vcf, csi -> [ meta, vcf ] }
                .join(VCF_SAMPLE_QC.out.keep),
            ch_pm_qc,
            channel.value([])     // already made haploid by VCF_SITE_FILTER
        )
        ch_popmap_out = ch_pm_qc
        ch_qc = ch_qc.mix(VCF_SAMPLE_QC.out.all.flatten(), VCF_SITE_FILTER.out.summary)
    }
    ch_versions = ch_versions.mix(BCFTOOLS_FILTER.out.versions)
    ch_qc = ch_qc.mix(BCFTOOLS_FILTER.out.log)

    // bcftools stats of the analysis VCF (nf-core module; also read by MultiQC)
    BCFTOOLS_STATS ( BCFTOOLS_FILTER.out.vcf_index, [ [:], [] ], [ [:], [] ], [ [:], [] ], [ [:], [] ], [ [:], [] ] )
    ch_versions = ch_versions.mix(versionTuplesToYaml(BCFTOOLS_STATS.out.versions_bcftools))

    // 4. CLONALITY: multilocus LD (r̄d) per population on the analysis VCF — clonal reproduction,
    //    selfing or hidden substructure violate the random mating the SFS models assume
    if (!params.skip_clonality) {
        CLONALITY ( BCFTOOLS_FILTER.out.thinned, ch_popmap_out )
        ch_qc = ch_qc.mix(CLONALITY.out.tsv, CLONALITY.out.json)
        ch_versions = ch_versions.mix(CLONALITY.out.versions)
    }

    emit:
    vcf      = BCFTOOLS_FILTER.out.vcf      // [ meta, vcf.gz ]  every SNP (unless --thin_all): SFS, GADMA, psi, diversity
    thinned  = BCFTOOLS_FILTER.out.thinned  // [ meta, vcf.gz ]  LD-thinned: ADMIXTURE, PCA, TreeMix
    untrimmed = ch_untrimmed.first()        // site-QC'd, before transversion filter / thinning
    site_summary = ch_site_summary          // VCF_SITE_FILTER summary (depth cap) or []
    mixture  = ch_mixture                   // MIXTURE_QC summary (flags for GENOTYPE_QC to reuse) or []
    popmap   = ch_popmap_out                // cleaned popmap (value channel)
    qc       = ch_qc.collect()              // list of QC files for the report
    stats    = BCFTOOLS_STATS.out.stats
    versions = ch_versions
}
