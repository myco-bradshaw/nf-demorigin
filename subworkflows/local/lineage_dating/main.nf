include { BUILD_SFS       } from '../../../modules/local/build_sfs/main'
include { GADMA           } from '../../../modules/local/gadma/main'
include { GADMA_SUMMARIZE } from '../../../modules/local/gadma_summarize/main'
include { GADMA_CI        } from '../../../modules/local/gadma_ci/main'

/*
 * Dating separate introductions. INTRODUCTIONS splits a region with more than one lineage on the sample
 * tree into lineages (<region>_L1, ...) and names each one's source population; here each lineage is fitted
 * with its source as a two-population GADMA model (source first: the ancestral label), by default with a
 * founding epoch after the split (--lineage_structure 1,2), so the split time dates that introduction.
 * Same SNPs, units, bootstraps and GADMA settings as the main fits; Godambe CIs when bootstraps exist.
 */
workflow LINEAGE_DATING {
    take:
    ch_vcf       // [ meta, vcf ]  analysis VCF (every SNP)
    ch_lineages  // [ meta, lineage_popmap, lineage_sets ]  from INTRODUCTIONS (absent: nothing to date)
    ch_callable  // callable_sites.json (value channel) or []

    main:
    ch_versions = channel.empty()
    def struct = params.lineage_structure ? params.lineage_structure.toString() : '1,2'
    def migs   = params.test_migration ? [false, true] : [params.no_migrations as boolean]

    ch_popmap = ch_lineages.map { it[1] }.first()
    ch_runs = ch_lineages
        .flatMap { meta, pm, sets -> sets.readLines().findAll { it.trim() } }
        .map { line ->
            def pops = line.trim().split(',').collect { it.trim() }
            def sid = "lineage_${pops.join('-')}"
            // projections chosen per set: a fixed --projections belongs to the main sets' populations
            [ id: "${sid}__${pops.join('-')}", set_id: sid, order_id: pops.join('-'), pops: pops, projections: 'auto' ]
        }

    BUILD_SFS ( ch_runs.combine(ch_vcf.map { it[1] }), ch_popmap )
    ch_versions = ch_versions.mix(BUILD_SFS.out.versions.first())

    ch_fits = BUILD_SFS.out.sfs.join(BUILD_SFS.out.boot)
        .flatMap { meta, fs, js, boot ->
            migs.collect { nm ->
                def mid = "st${struct.replace(',', '')}" + (nm ? '_nomig' : '')
                [ meta + [ id: "${meta.id}__${mid}", topo_id: meta.id, model_id: mid, final_structure: struct,
                           no_migrations: nm ], fs, js, boot ]
            }
        }

    GADMA ( ch_fits, ch_callable )
    ch_versions = ch_versions.mix(GADMA.out.versions.first())

    GADMA_SUMMARIZE ( GADMA.out.results.join(ch_fits.map { meta, fs, js, boot -> [ meta, fs, js ] }) )
    ch_versions = ch_versions.mix(GADMA_SUMMARIZE.out.versions.first())

    ch_ci = channel.empty()
    if (!params.skip_ci && params.n_bootstrap >= 2) {
        GADMA_CI ( GADMA.out.models.join(ch_fits) )
        ch_ci = GADMA_CI.out.ci.map { meta, tsv, js -> js }
        ch_versions = ch_versions.mix(GADMA_CI.out.versions.first())
    }

    emit:
    files    = GADMA_SUMMARIZE.out.json.map { it[1] }.mix(ch_ci)
    versions = ch_versions
}
