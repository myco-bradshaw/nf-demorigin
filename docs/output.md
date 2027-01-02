# demorigin: Output

The output folders and files, and how to read the report. How each analysis works is in [methods.md](methods.md).

## Contents

- [Outputs](#outputs)
- [Reading the report](#reading-the-report)

## Outputs

```
results/
├── report/                    START HERE
│   ├── demorigin_report.html       the conclusions, their caveats, an interactive map, tables and all figures
│   ├── summary_verdicts.txt/.tsv   the conclusions as text
│   ├── topology_ranking.tsv, model_tests.tsv, tree_check.tsv, goodness_of_fit.tsv, repeat_parameters.tsv
│   │                               GADMA fits ranked, model comparisons, the tree checks, fit quality, stability
│   ├── split_timeline.tsv, split_timeline_checks.tsv, trio_consistency.tsv, trio_time_order.tsv
│   │                               split times per pair of populations, compared across population sets
│   ├── lineage_dates.tsv           split time of each separately introduced lineage
│   ├── origin_estimates.tsv, population_refinement.tsv, temporal_signal.tsv, clonality_rbard.tsv
│   ├── diyabc_*.tsv, haplotype_*.tsv, pilot_summary.tsv
│   └── figures/                    every figure (PNG, some also PDF)
├── tables/demorigin_results.xlsx   every reported statistic, one sheet per table (see below)
├── multiqc/multiqc_report.html     read and VCF quality control, software versions, parameters
├── pipeline_info/
│   ├── software_methods.md         a methods paragraph for your paper (only tools that ran) with references
│   ├── software_versions.yml/.tsv  the version of every tool and library used
│   ├── params_<date>.json          every parameter of the run
│   └── execution report, timeline, trace, DAG
│
├── variant_calling/           (--input)
│   ├── cohort.vcf.gz               the joint-genotyped raw VCF
│   ├── gvcf/                       one GVCF per sample, to add samples later without recalling (--save_gvcf)
│   ├── bam/                        duplicate-marked BAMs (only with --save_alignments; large)
│   ├── fastp/                      trimming reports
│   └── qc/                         read_mapping_qc.tsv, mapping_summary.json, <sample>.bam_qc.json, damage and depth plots,
│                                   samtools_stats/, callable_sites.json/.tsv (callable bp: joint, per population, per sample)
├── ancestral/                 (--outgroup_genomes) SNPs polarised per outgroup
├── vcf_site_filter/           the VCF after the site and genotype filters, and the sites left after each step
├── vcf_sample_qc/qc/          sample_qc.tsv, popmap.qc.txt, clone_groups.tsv, relatedness.tsv, pca.tsv, qc_summary.json, figures/
├── genotype_qc/               mixed samples, reference bias and diversity: per sample, per population, summary, figure
├── filtered_vcf/              the analysis VCF (every SNP), the thinned one (.thinned), and the filter log
├── clonality/                 r̄d per population
│
├── structure/                 f-statistics (fstats_*), introductions_* (sample tree, lineages and sources), admixture/, treemix/
├── refinement/                (--refine_populations auto or a previous run) refined_samples.tsv, refined_populations.tsv,
│                              refined_pop_coords.csv, refined_popmap.txt, refined.md (every change and why)
├── origin/                    ψ for every pair, the ψ/TDOA search and its bootstrap, diversity per population and the cline
├── haplotype_checks/          haplotype_checks.json (findings, crash ages) and .png; haplotype_specimens.tsv (identical stretches,
│                              flags), _population_pairs.tsv and _specimen_pairs.tsv (sharing), _linkage.tsv
├── old_sample_sensitivity/    (collection years) the statistics with and without old specimens
├── temporal_signal/           (collection years and an outgroup) the clock test and the rate per year
│
├── sfs/                       <set>__<order>.fs, the spectra (dadi/moments format), and what went into each (.json)
├── tree_check/                which tree each set of three supports, before any fit
├── gadma/<set>/               GADMA's own output for every fit
├── gadma_summary/<set>/       each fit's tree, splits, sizes and migration; the model as demes YAML, and drawn
├── gadma_ci/<set>/            95% confidence intervals of each fit
├── gadma_ci_refit/            fallback intervals for each set's best model where those failed
├── museum_bias/               (collection years and a mutation rate) how much old specimens shift the split times
├── gadma_checkpoints/         the state of running fits and the finished ones. A rerun reuses it: keep it while you work
└── diyabc/                    (--demography diyabc) diyabc_summary.json (findings) and .png; votes per claim, per history and
                               per run; scenarios.txt, the histories compared (edit a copy for --diyabc_scenarios).
                               With --diyabc_test_origin, the same as diyabc_origin_* and scenarios_origin.txt
```

**Excel workbook (`tables/demorigin_results.xlsx`).** Its README sheet describes every sheet and its key columns. Sheets appear only when the step ran:

| Topic | Sheets |
|---|---|
| Overview | Summary, Run_info, Software_versions, References |
| Reads and QC | Read_mapping, Callable_sites, QC_site_filters, QC_samples, QC_clone_groups, QC_relatedness, QC_PCA, Genotype_QC_samples, Genotype_QC_populations, Clonality_rbard, Ancestral_alleles |
| Diversity and origin | Population_stats, Psi_pairs, Psi_specimen_pairs, Psi_specimen_points, Origin_estimates |
| Structure and introductions | ADMIXTURE_CV, ADMIXTURE_Q, F3_admixture, F3_outgroup, F4_D, TreeMix_models, TreeMix_migrations, Introductions, Lineages, Lineage_dates, Introduction_clades, Sample_sources, Population_refinement |
| GADMA | Tree_check, Topology_ranking, Model_tests, Goodness_of_fit, Repeat_parameters, GADMA_runs, GADMA_repeats, GADMA_demes, GADMA_epochs, GADMA_splits, GADMA_migration, GADMA_parameter_CI, GADMA_CI_refit, Pilot_summary |
| Split times | Split_timeline, Split_timeline_checks, Trio_consistency, Trio_time_order, Museum_bias, Temporal_signal |
| DIYABC | DIYABC_claims, DIYABC_histories, DIYABC_runs; for the origin DIYABC_origin, DIYABC_origin_histories, DIYABC_origin_runs |
| Haplotype checks | Haplotype_specimens, Haplotype_pop_pairs, Haplotype_specimen_pairs, Haplotype_linkage |
| Old specimens | Sensitivity_populations, Sensitivity_psi, Sensitivity_samples, Sensitivity_specimens |

Numbers are stored as numbers, headers are frozen, and every sheet has filters.

**Software versions.** Every module records the versions of the tools and Python libraries it actually used, including GADMA, moments, dadi, demes, numpy, scipy and matplotlib, not just the scripts. These records are merged at the end of the run.

**Maps** are drawn with cartopy from Natural Earth coastlines, land, ocean and borders bundled in `assets/natural_earth` (public domain, 1:50m for regional maps and 1:110m for continental ones), so the report needs no internet access. If the files cannot be read, the maps are drawn without coastlines and the run log says so.

**Reading ψ:** ψ(i,j) > 0 means derived alleles are at higher frequency in *i*, i.e. *i* is farther from the origin. The populations with the most negative mean signed ψ sit nearest the origin.

## Reading the report

The summary is grouped into three blocks:
- **Answers:** the order of the populations by ψ, origin estimates that are locations, best topologies, founder events, dated splits. An answer that carries its own warning is marked ⚠.
- **Caveats that change interpretation:** origin searches that did not find a location (`reading` in `origin_estimates.tsv`: `direction only` or `not supported`), non-convergence, poor fit, inconsistent sets, mixed samples, reference bias, removed old specimens.
- **Data notes:** QC counts, units, descriptive statistics; collapsed by default.

Each verdict's group is set where the report writes it. A few content-dependent ones (goodness of fit, repeat agreement, dating, clonality, old-specimen sensitivity) are sorted by their wording. A test builds a whole report from `tests/data/report_fixture` and fails if any warning lands among the collapsed notes.

The same grouping is in `summary_verdicts.txt`, `summary_verdicts.tsv` and the Excel `Summary` sheet.
