include { PSI_ORIGIN      } from '../../../modules/local/psi_origin/main'
include { DIVERSITY_CLINE } from '../../../modules/local/diversity_cline/main'

workflow ORIGIN_INFERENCE {
    take:
    ch_vcf      // [ meta, vcf ]
    ch_popmap
    ch_coords
    ch_per_bp   // genotype_qc_populations.tsv or [] (cline on pi per callable bp when available)
    ch_pop_region // refined population -> original region (--population_refinement) or []

    main:
    ch_versions = channel.empty()
    ch_psi = channel.empty()

    if (params.ancestral != 'none') {
        ch_sample_coords = params.sample_coords ? channel.fromPath(params.sample_coords, checkIfExists: true).first() : channel.value([])
        PSI_ORIGIN ( ch_vcf, ch_popmap, ch_coords, ch_sample_coords )
        ch_psi = PSI_ORIGIN.out.results.map { it[1] }
        ch_versions = ch_versions.mix(PSI_ORIGIN.out.versions)
    } else {
        log.warn "--ancestral none: alleles are unpolarised, so the psi/TDOA origin test is skipped. " +
                 "Provide outgroup samples (--ancestral outgroup --outgroup_pop NAME) or INFO/AA (--ancestral aa)."
    }

    DIVERSITY_CLINE ( ch_vcf, ch_popmap, ch_coords, ch_per_bp, ch_pop_region )
    ch_versions = ch_versions.mix(DIVERSITY_CLINE.out.versions)

    emit:
    psi       = ch_psi                                   // list of files
    diversity = DIVERSITY_CLINE.out.results.map { it[1] } // list of files
    versions  = ch_versions
}
