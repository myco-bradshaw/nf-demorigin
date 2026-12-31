include { BUILD_SFS       } from '../../../modules/local/build_sfs/main'
include { TREE_CHECK      } from '../../../modules/local/tree_check/main'
include { GADMA           } from '../../../modules/local/gadma/main'
include { GADMA_SUMMARIZE } from '../../../modules/local/gadma_summarize/main'
include { GADMA_CI        } from '../../../modules/local/gadma_ci/main'
include { GADMA_CI_REFIT  } from '../../../modules/local/gadma_ci_refit/main'
include { MUSEUM_BIAS     } from '../../../modules/local/museum_bias/main'

/*
 * GADMA labels populations "from most ancient to least ancient": label 1 is the
 * ancestral lineage, and the most recently formed population takes part in the
 * next split. For a given set of populations the label ORDER therefore encodes
 * the topology. With 3 populations there are 3 distinct rooted topologies, one
 * per choice of first label; swapping labels 2 and 3 gives an equivalent model.
 * We run GADMA once per distinct topology and compare likelihoods (all runs in a
 * set share the same number of parameters).
 */
def candidateOrders(List pops, String mode) {
    if (mode == 'fixed' || pops.size() <= 2) return [ pops ]
    return pops.collect { first -> [ first ] + (pops - first) }
}

/*
 * Models fitted for every topology. --model_structures 'a,b,c;d,e,f' lists GADMA final
 * structures (time periods before the first split, between splits, after the last split);
 * --test_migration adds a no-migration variant of each. All fits of a population set are
 * compared by CLAIC: topology x structure x migration.
 */
def modelsFor(int k, String structures, String finalStructure, boolean noMig, boolean testMig) {
    def dflt = ((['2'] + ['1'] * (k - 1)).take(k)).join(',')
    def list = structures ? structures.split(';').collect { it.trim() } : [ finalStructure ?: dflt ]
    list = list.findAll { it.split(',').size() == k }
    if (!list) list = [ dflt ]
    def migs = testMig ? [false, true] : [noMig]
    return list.collectMany { st ->
        migs.collect { nm ->
            [ id: "st${st.replace(',', '')}" + (nm ? '_nomig' : ''), final_structure: st, no_migrations: nm ]
        }
    }
}

/*
 * The model of a --pilot run: the most demanding of the full run's models for a set (most time periods, then with
 * migration), so its run time and convergence are not better than the full run's.
 */
def pilotModel(List models) {
    return models.max { m -> 2 * m.final_structure.split(',').collect { it.trim() as int }.sum() + (m.no_migrations ? 0 : 1) }
}

/*
 * --pop_sets auto: trios chosen greedily so that every pair of populations is fitted together at least
 * once (GADMA fits at most 3 populations). Each step takes the trio covering the most pairs not yet
 * covered; ties go to trios sharing two populations with an already chosen trio (shared pairs feed the
 * cross-set consistency check), then to alphabetical order (reproducible).
 */
def autoPopSets(List pops) {
    pops = pops.sort(false)   // copy: do not reorder the caller's list
    if (pops.size() <= 3) return [ pops ]
    def n = pops.size()
    def pairKey = { a, b -> [a, b].sort().join('|') }
    def pairsOf = { t -> [[t[0], t[1]], [t[0], t[2]], [t[1], t[2]]].collect { pairKey.call(it[0], it[1]) } }
    def uncovered = (0..<n).collectMany { i -> ((i + 1)..<n).collect { j -> pairKey.call(pops[i], pops[j]) } } as Set
    def trios = (0..<n).collectMany { i ->
        ((i + 1)..<n).collectMany { j -> ((j + 1)..<n).collect { k -> [pops[i], pops[j], pops[k]] } }
    }
    def chosen = []
    // each step covers at least one new pair, so as many steps as pairs always suffice
    (1..uncovered.size()).each {
        if (!uncovered) return
        def best = trios.findAll { !(it in chosen) }.max { t ->
            def gain = pairsOf.call(t).count { it in uncovered }
            def overlap = chosen.any { c -> (c.intersect(t)).size() == 2 } ? 1 : 0
            gain * 10 + overlap
        }
        chosen << best
        uncovered.removeAll(pairsOf.call(best))
    }
    return chosen
}

/*
 * The population sets GADMA fits (--pop_sets: auto, given, or all populations when there are at most 3)
 * and the number of models a full run fits. Errors stop the run with advice. quiet: a check without the log line.
 */
def gadmaPlan(List pop_names, boolean quiet) {
    def all_pops = pop_names.unique().findAll { it != params.outgroup_pop }
    def sets
    if (params.pop_sets?.toString() == 'auto') {
        sets = autoPopSets(all_pops)
        if (!quiet) log.info "--pop_sets auto: ${sets.size()} population set(s) covering every pair of ${all_pops.size()} populations: " +
                 sets.collect { it.join(',') }.join(' ; ')
    } else if (params.pop_sets) {
        sets = params.pop_sets.toString().split(';').collect { it.split(',').collect { p -> p.trim() } }
    } else if (all_pops.size() <= 3) {
        sets = [ all_pops ]
    } else {
        error "Found ${all_pops.size()} populations (${all_pops.join(',')}). GADMA structure models support at most 3. " +
              "Supply --pop_sets auto (trios covering every pair) or your own, e.g. --pop_sets '${all_pops.take(3).join(',')};${all_pops.takeRight(3).join(',')}'"
    }
    if (!sets || sets.any { !it }) error "No population sets for GADMA (populations: ${all_pops.join(', ') ?: 'none'})"
    sets.each { st ->
        if (st.size() > 3) error "Population set ${st} has >3 populations; GADMA structure models support at most 3"
        projectionsOf(st)
        def unknown = st - all_pops
        if (unknown) error "Population(s) ${unknown} in --pop_sets not found among the model populations (${all_pops.join(', ')})" +
                           (quiet ? '' : ": misspelt, or none of its samples passed the QC") + (params.refine_populations && params.refine_populations.toString() != 'off'
                               ? ". The population refinement renamed populations: use --pop_sets auto or the new names." : '')
    }
    def structures = params.model_structures ? params.model_structures.toString() : ''
    def fin_struct = params.final_structure ? params.final_structure.toString() : ''
    def n_full_fits = sets.sum { st ->
        candidateOrders(st, params.topologies).size() *
        modelsFor(st.size(), structures, fin_struct, params.no_migrations as boolean, params.test_migration as boolean).size()
    }
    return [ sets: sets, n_full_fits: n_full_fits ]
}

/*
 * --projections as population -> chromosomes, or null for auto. The values are given in the order of the set and stay with
 * their populations in every topology (which reorders them): spectra of different sizes have incomparable likelihoods.
 */
def projectionsOf(List st) {
    def given = params.projections?.toString()?.trim()
    if (!given || given in ['auto', 'null', 'false']) return null
    def n = given.split(',').collect { it.trim() }
    if (n.size() != st.size() || n.any { !(it ==~ /[0-9]+/) })
        error "--projections ${given}: give one number of chromosomes for each population of the set ${st.join(',')}, in that order, or leave it out (auto)."
    return [ st, n ].transpose().collectEntries()
}

workflow GADMA_INFERENCE {
    take:
    ch_vcf      // [ meta, vcf ]
    ch_popmap   // path
    ch_pop_names // population names of the models (value channel holding a list)
    ch_callable // callable_sites.json (value channel) or [] — genome-wide callable length for absolute units
    ch_years    // sample,year table (value channel) or [] — collection years for MUSEUM_BIAS
    has_years   // boolean: collection years are known (built with the workflow)
    ch_haploid  // haploid sample names (value channel) or []

    main:
    def thinned_sfs = params.thin_all && params.thin_window && !(params.thin_window.toString().toLowerCase() in ['null', 'none', 'false', '0'])
    if (params.linked_snps == null && !thinned_sfs && params.n_bootstrap < 2)
        log.warn "The SFS uses every SNP (linked), but --n_bootstrap ${params.n_bootstrap} gives no bootstrap spectra: " +
                 "GADMA ranks its models by AIC as if the SNPs were unlinked, which favours extra parameters. " +
                 "Use --n_bootstrap 100 (or more) for CLAIC, or --thin_all for an unlinked SNP set."
    ch_versions = channel.empty()

    // model settings (needed for the full-run fit count before any pilot restriction)
    def structures = params.model_structures ? params.model_structures.toString() : ''
    def fin_struct = params.final_structure ? params.final_structure.toString() : ''
    def test_mig   = params.test_migration as boolean
    def topo_mode  = params.pilot ? 'fixed' : params.topologies

    // the population sets and topologies: worked out once the population names are known (they come from
    // the popmap, or from the population refinement, which can run inside this pipeline)
    ch_plan = ch_pop_names.map { names -> gadmaPlan(names, false) }

    // --pilot: one set (the first, in the order given = its first label is the ancestral lineage),
    // one topology, the most demanding of the full run's models, at the real GADMA settings (repeats, iterations)
    ch_runs = ch_plan.flatMap { plan ->
        def sets = params.pilot ? [ plan.sets[0] ] : plan.sets
        if (params.pilot)
            log.info "PILOT: set ${sets[0].join(',')}, topology as given, model " +
                     "${pilotModel(modelsFor(sets[0].size(), structures, fin_struct, params.no_migrations as boolean, test_mig)).id}, " +
                     "${params.gadma_repeats} repeats; the full run would fit ${plan.n_full_fits} models"
        sets.collectMany { st ->
            def set_id = st.join('-')
            def proj = projectionsOf(st)
            candidateOrders(st, topo_mode).collect { order ->
                [ id: "${set_id}__${order.join('-')}", set_id: set_id, order_id: order.join('-'), pops: order ] +
                    (proj ? [ projections: order.collect { p -> proj[p] }.join(',') ] : [:])
            }
        }
    }

    BUILD_SFS (
        ch_runs.combine(ch_vcf.map { it[1] }),
        ch_popmap
    )
    ch_versions = ch_versions.mix(BUILD_SFS.out.versions.first())

    // which tree each set of three populations supports, read from its spectrum before any fit (one topology's
    // spectrum is enough: the others hold the same data with the populations in another order)
    ch_spectra = BUILD_SFS.out.sfs.join(BUILD_SFS.out.boot)
    TREE_CHECK (
        ch_spectra
            .filter { meta, fs, js, boot -> meta.pops.size() == 3 && meta.order_id == meta.set_id }
            .map { meta, fs, js, boot -> [ meta, fs, boot ] }
    )
    ch_versions = ch_versions.mix(TREE_CHECK.out.versions.first())

    // --topologies supported: fit only the tree the check supports; every tree of a set whose check is not clear
    ch_to_fit = ch_spectra
    if (topo_mode == 'supported') {
        ch_keep = TREE_CHECK.out.json.map { meta, js ->
            def tc = new groovy.json.JsonSlurper().parseText(js.text)
            log.info "Tree check ${tc.set_id}: " + (tc.status == 'clear' ? "${tc.first} splits off first; fitting this tree only"
                                                                         : "${tc.status}; fitting every tree")
            [ meta.set_id, tc.keep_first ]
        }
        ch_to_fit = ch_spectra
            .filter { meta, fs, js, boot -> meta.pops.size() == 3 }
            .map { meta, fs, js, boot -> [ meta.set_id, meta, fs, js, boot ] }
            .combine(ch_keep, by: 0)
            .filter { set_id, meta, fs, js, boot, keep -> meta.pops[0] in keep }
            .map { set_id, meta, fs, js, boot, keep -> [ meta, fs, js, boot ] }
            .mix(ch_spectra.filter { meta, fs, js, boot -> meta.pops.size() < 3 })
    }

    // one SFS (+ bootstraps) per topology, shared by every model fitted to it
    ch_fits = ch_to_fit
        .flatMap { meta, fs, js, boot ->
            def models = modelsFor(meta.pops.size(), structures, fin_struct, params.no_migrations as boolean, test_mig)
            (params.pilot ? [ pilotModel(models) ] : models).collect { m ->
                [ meta + [ id: "${meta.id}__${m.id}", topo_id: meta.id, model_id: m.id,
                           final_structure: m.final_structure, no_migrations: m.no_migrations ],
                  fs, js, boot ]
            }
        }

    GADMA ( ch_fits, ch_callable )   // [ meta, fs, json, bootstrap_dir ], callable_sites.json or []
    ch_versions = ch_versions.mix(GADMA.out.versions.first())

    GADMA_SUMMARIZE ( GADMA.out.results.join(ch_fits.map { meta, fs, js, boot -> [ meta, fs, js ] }) )
    ch_versions = ch_versions.mix(GADMA_SUMMARIZE.out.versions.first())

    // Godambe 95% CIs for every run's best model (needs block-bootstrap spectra)
    ch_ci = channel.empty()
    if (!params.skip_ci && params.n_bootstrap >= 2) {
        // the graph comes straight from GADMA's exported models (the file GADMA_SUMMARIZE copies), compared
        // by content: editing the summary step, or reusing a finished GADMA fit, does not rerun the CIs
        GADMA_CI (
            GADMA.out.models.join(ch_fits)
        )
        ch_ci = GADMA_CI.out.ci.map { meta, tsv, js -> js }
        ch_versions = ch_versions.mix(GADMA_CI.out.versions.first())

        // fallback CIs for each set's best model when its Godambe CIs failed (re-optimise, then
        // bootstrap refits); nothing is refitted when they are complete
        if (params.ci_refit) {
            ch_refit_in = GADMA_SUMMARIZE.out.json
                .join(GADMA_CI.out.ci.map { meta, tsv, js -> [ meta, js ] })
                .join(GADMA.out.results)
                .join(ch_fits.map { meta, fs, js, boot -> [ meta, fs, boot ] })
                .map { meta, sj, cj, gdir, fs, boot -> [ meta.set_id, sj, cj, gdir, fs, boot ] }
                .groupTuple()
                .map { sid, sjs, cjs, gdirs, fss, boots -> [ [ id: sid, set_id: sid ], sjs, cjs, gdirs, fss.unique(), boots.unique() ] }
            GADMA_CI_REFIT ( ch_refit_in )
            ch_ci = ch_ci.mix(GADMA_CI_REFIT.out.ci.map { meta, js, tsv -> js })
            ch_versions = ch_versions.mix(GADMA_CI_REFIT.out.versions.first())
        }
    }

    // museum-sample bias of each set's best model: simulate it with the real collection times, refit as if
    // every sample were contemporary, and compare (absolute units and collection years needed)
    ch_bias = channel.empty()
    def g_known = params.generation_time || params.generation_time_range
    if (!params.skip_museum_bias && !params.pilot && params.mutation_rate && g_known && has_years) {
        ch_cis_all = params.skip_ci || params.n_bootstrap < 2 ? channel.value([]) :
            GADMA_CI.out.ci.map { meta, tsv, js -> js }.collect().ifEmpty([])
        ch_bias_in = GADMA_SUMMARIZE.out.json
            .join(GADMA.out.results)
            .join(ch_fits.map { meta, fs, js, boot -> [ meta, fs ] })
            .map { meta, sj, gdir, fs -> [ meta.set_id, sj, gdir, fs ] }
            .groupTuple()
            .map { sid, sjs, gdirs, fss -> [ [ id: sid, set_id: sid ], sjs, gdirs, fss.unique() ] }
        MUSEUM_BIAS ( ch_bias_in, ch_cis_all, ch_popmap, ch_years, ch_haploid )
        ch_bias = MUSEUM_BIAS.out.bias.map { meta, js, tsv -> js }
        ch_versions = ch_versions.mix(MUSEUM_BIAS.out.versions.first())
    } else if (!params.skip_museum_bias && has_years && params.mutation_rate && !g_known) {
        log.warn "Museum-sample bias of the split times not estimated: give --generation_time or --generation_time_range"
    } else if (!params.skip_museum_bias && !params.pilot && has_years && !params.mutation_rate) {
        log.info "Museum-sample bias of the split times not estimated: it needs --mutation_rate and a generation time"
    }

    emit:
    bias      = ch_bias
    trees     = TREE_CHECK.out.json.map { it[1] }.mix(TREE_CHECK.out.tsv.map { it[1] })
    summaries = GADMA_SUMMARIZE.out.json.map { it[1] }
    pngs      = GADMA_SUMMARIZE.out.pngs.map { it[1] }.flatten()
    ci        = ch_ci
    full_fits = ch_plan.map { it.n_full_fits }
    versions  = ch_versions
}
