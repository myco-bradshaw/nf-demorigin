//
// DIYABC Random Forest: in which order were the regions colonised? (--demography diyabc)
//
include { DIYABC_BUILD    } from '../../../modules/local/diyabc_build/main'
include { DIYABC_PREPARE  } from '../../../modules/local/diyabc_prepare/main'
include { DIYABC_SIMULATE } from '../../../modules/local/diyabc_simulate/main'
include { DIYABC_FOREST   } from '../../../modules/local/diyabc_forest/main'
include { DIYABC_SUMMARY  } from '../../../modules/local/diyabc_summary/main'

workflow DIYABC_INFERENCE {
    take:
    ch_vcf       // [ meta, vcf ]: every filtered SNP
    ch_popmap    // the population models' popmap (refined, if a refinement is used)
    ch_regions   // the original regions' popmap when a refinement is used, or []: taken if the refined one lacks a population
    ch_years     // collection years, or []
    ch_checks    // haplotype_checks.json, or []

    main:
    ch_versions = channel.empty()
    // fixed commits: the simulator has no releases to pin
    def commit = 'e377bebdc1a5e8894dcb942223edbf79c550039f'
    def dcmt   = '214aaca2425fd834256d7c0bf9f7eabf25ea211b'

    if (params.diyabc_simulator) {
        ch_simulator = channel.value(file(params.diyabc_simulator, checkIfExists: true))
    } else {
        DIYABC_BUILD (
            sourceArchive("https://github.com/diyabc/diyabc/archive/${commit}.tar.gz"),
            sourceArchive("https://github.com/MersenneTwister-Lab/dcmt/archive/${dcmt}.tar.gz"),
            commit
        )
        ch_simulator = DIYABC_BUILD.out.simulator
        ch_versions  = ch_versions.mix(DIYABC_BUILD.out.versions)
    }

    DIYABC_PREPARE (
        ch_vcf, ch_popmap, ch_regions, ch_years, ch_checks,
        params.diyabc_scenarios ? channel.value(file(params.diyabc_scenarios, checkIfExists: true)) : channel.value([])
    )
    ch_runs = DIYABC_PREPARE.out.runs.flatten().map { run -> [ run.name ] + ['obs.snp', 'headerRF.txt', 'run.json'].collect { f -> run.resolve(f) } }
    DIYABC_SIMULATE ( ch_runs, ch_simulator )
    DIYABC_FOREST ( DIYABC_SIMULATE.out.run, DIYABC_PREPARE.out.plan.first() )
    DIYABC_SUMMARY ( DIYABC_FOREST.out.json.toSortedList { a, b -> a.name <=> b.name }, DIYABC_PREPARE.out.plan )
    ch_versions = ch_versions.mix(DIYABC_PREPARE.out.versions, DIYABC_SIMULATE.out.versions, DIYABC_FOREST.out.versions,
                                  DIYABC_SUMMARY.out.versions)

    emit:
    files    = DIYABC_SUMMARY.out.json.mix(DIYABC_SUMMARY.out.tsv, DIYABC_SUMMARY.out.png, DIYABC_PREPARE.out.scenarios).flatten()
    versions = ch_versions
}

// a source archive to download; any file in a stub run, which then needs no internet
def sourceArchive(url) {
    return workflow.stubRun ? file("${projectDir}/nextflow.config") : file(url)
}
