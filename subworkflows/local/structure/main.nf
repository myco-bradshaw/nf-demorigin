include { STRUCTURE_FSTATS } from '../../../modules/local/structure_fstats/main'
include { ADMIXTURE_PREP   } from '../../../modules/local/admixture_prep/main'
include { ADMIXTURE        } from '../../../modules/nf-core/admixture/main'
include { ADMIXTURE_GATHER } from '../../../modules/local/admixture_gather/main'
include { versionTuplesToYaml } from '../utils_nfcore_demorigin_pipeline'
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

    // ADMIXTURE: PLINK input once, then one nf-core ADMIXTURE run per K = 1..--admixture_kmax (in parallel),
    // gathered with each K's cross-validation error
    ADMIXTURE_PREP ( ch_vcf, ch_popmap )
    ch_admix_in = ADMIXTURE_PREP.out.plink
        .combine(channel.of(1..(params.admixture_kmax as int)))
        .multiMap { meta, bed, bim, fam, k ->
            data: [ meta + [ id: "${meta.id}_K${k}", run_id: meta.id, k: k ], bed, bim, fam ]
            k:    k
        }
    ADMIXTURE ( ch_admix_in.data, ch_admix_in.k )
    ADMIXTURE_GATHER (
        ADMIXTURE.out.ancestry_fractions.join(ADMIXTURE.out.log)
            .map { meta, q, lg -> [ meta.run_id, q, lg ] }
            .groupTuple(size: params.admixture_kmax as int)
            .combine(ADMIXTURE_PREP.out.plink.map { meta, bed, bim, fam -> [ meta.id, meta, fam ] }, by: 0)
            .map { id, qs, lgs, meta, fam -> [ meta, qs, lgs, fam ] }
    )
    ch_versions = ch_versions.mix(ADMIXTURE_PREP.out.versions, ADMIXTURE_GATHER.out.versions, versionTuplesToYaml(ADMIXTURE.out.versions_admixture))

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
        .mix(TREEMIX.out.results.map { it[1] }, ADMIXTURE_GATHER.out.results.map { it[1] }, ch_intro)
        .flatten()
        .collect()
    lineages = ch_lineages   // [ meta, lineage_popmap, lineage_sets ] when a region holds > 1 lineage
    versions = ch_versions
}
