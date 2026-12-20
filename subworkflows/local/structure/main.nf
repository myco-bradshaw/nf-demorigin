include { STRUCTURE_FSTATS } from '../../../modules/local/structure_fstats/main'
include { ADMIXTURE        } from '../../../modules/local/admixture/main'
include { TREEMIX          } from '../../../modules/local/treemix/main'
include { INTRODUCTIONS    } from '../../../modules/local/introductions/main'

/*
 * Population structure and admixture:
 *   f3 / outgroup-f3 / f4-D (python, block jackknife), ADMIXTURE K=1..kmax with CV,
 *   TreeMix m=0..max_m rooted on the outgroup (samples, or the ANCESTRAL pseudo-population
 *   built from polarised alleles), and the sample tree and per-sample sources that count separate
 *   lineages (introductions) per region (all SNPs).
 */
workflow STRUCTURE {
    take:
    ch_vcf      // [ meta, vcf ]  LD-thinned
    ch_popmap
    ch_vcf_all  // [ meta, vcf ]  every SNP (block bootstraps handle linkage)
    ch_years    // sample,year table (value channel) or []

    main:
    ch_versions = channel.empty()

    STRUCTURE_FSTATS ( ch_vcf, ch_popmap )
    ch_versions = ch_versions.mix(STRUCTURE_FSTATS.out.versions)

    def root = params.outgroup_pop ?: (params.ancestral != 'none' ? 'ANCESTRAL' : '')
    TREEMIX ( STRUCTURE_FSTATS.out.treemix_input, root )
    ch_versions = ch_versions.mix(TREEMIX.out.versions)

    ADMIXTURE ( ch_vcf, ch_popmap )
    ch_versions = ch_versions.mix(ADMIXTURE.out.versions)

    ch_intro = channel.empty()
    ch_lineages = channel.empty()
    if (!params.skip_introductions) {
        INTRODUCTIONS ( ch_vcf_all, ch_popmap, ch_years )
        ch_intro    = INTRODUCTIONS.out.results.map { it[1] }
        ch_lineages = INTRODUCTIONS.out.lineages
        ch_versions = ch_versions.mix(INTRODUCTIONS.out.versions)
    }

    emit:
    files = STRUCTURE_FSTATS.out.fstats.map { meta, tsvs, js -> [tsvs, js].flatten() }
        .mix(TREEMIX.out.results.map { it[1] }, ADMIXTURE.out.results.map { it[1] }, ch_intro)
        .flatten()
        .collect()
    lineages = ch_lineages   // [ meta, lineage_popmap, lineage_sets ] when a region holds > 1 lineage
    versions = ch_versions
}
