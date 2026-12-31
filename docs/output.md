# demorigin: Output

The output folders and files, and how to read the report. How each analysis works is in [methods.md](methods.md).

## Contents

- [Outputs](#outputs)
- [Reading the report](#reading-the-report)

## Outputs

```
results/
├── variant_calling/         (--input) cohort.vcf.gz(.tbi): joint-genotyped raw VCF; gvcf/ per-sample GVCFs;
│                            fastp/ trimming reports; qc/ read_mapping_qc.tsv, mapping_summary.json (warnings),
│                            <sample>.bam_qc.json, mapping_damage.png, mapping_depth.png; qc/samtools_stats/
│                            <sample>.stats (samtools stats of the duplicate-marked BAM); bam/ (--save_alignments);
│                            callable_sites.json/.tsv (joint, per-population, per-sample callable bp)
├── genotype_qc/             genotype_qc_samples.tsv, genotype_qc_populations.tsv, genotype_qc_summary.json
├── vcf_site_filter/         site/genotype-filtered VCF, site_filter_summary.tsv (sites kept per step), bcftools stats
├── vcf_sample_qc/qc/        sample_qc.tsv, keep_samples.txt, popmap.qc.txt, clone_groups.tsv, relatedness.tsv, pca.tsv,
│                            qc_summary.json (incl. warnings), figures/ (sample_qc, pairwise_distance, pca)
├── filtered_vcf/            final analysis VCF + <name>.filtered.bcftools_stats.txt
├── sfs/                     <set>__<order>.fs (dadi/moments format) + .json (projections, sites used, site_fraction)
├── tree_check/              <set>.tree_check.tsv/.json: which tree each set of three supports, before any fit (pairwise
│                            difference, Fst, shared derived alleles, bootstrap support; status clear / unclear / conflict)
├── haplotype_checks/        haplotype_checks.json (findings, crash ages) and .png; haplotype_specimens.tsv (identical
│                            stretches per specimen, flags), _population_pairs.tsv and _specimen_pairs.tsv (sharing),
│                            _linkage.tsv (r² by distance)
├── diyabc/                  (--demography diyabc) diyabc_summary.json (findings) and .png; diyabc_groups.tsv (votes per claim),
│                            diyabc_histories.tsv (per history), diyabc_runs.tsv (data of each run, does it fit);
│                            scenarios.txt: the histories compared (edit a copy for --diyabc_scenarios)
├── gadma/<set>/             full GADMA output directory per topology run + params file
├── gadma_summary/<set>/     .summary.json (topology, splits, sizes, migrations, recomputed logL), demes YAML, demesdraw plot
├── ancestral/ (in prepare)  ancestral_alleles.summary.tsv/json: SNPs polarised per outgroup
├── gadma_ci/                <run>.ci.tsv / .ci.json: 95% CIs for each best model;
│                            <run>.ci_refit.json/.tsv: fallback CIs for each set's best model when Godambe failed
├── old_sample_sensitivity/  sensitivity_populations/psi/samples/specimens.tsv, sensitivity_summary.json (with --sample_years)
├── structure/               fstats_*.tsv, admixture/ (cv_errors, K*.Q, K*.log), treemix/ (m*.treeout.gz …)
├── refinement/              (--refine_populations auto or a previous run) refined_samples.tsv, refined_populations.tsv,
│                            refined_pop_coords.csv, refined_popmap.txt, refined.md (every change and why)
├── temporal_signal/        temporal_signal.json (slope, bootstrap CI, randomisation p, rate per year, verdict), temporal_signal_samples.tsv
├── origin/                  psi_pairs.tsv (all pops), psi_grid/bootstrap.tsv (TDOA over origin_pops), psi_summary.json,
│                            psi_specimen_*.tsv (with --sample_coords),
│                            diversity_by_pop.tsv (He, π, θW, Tajima's D), diversity_grid.tsv, diversity_summary.json
├── report/
│   ├── demorigin_report.html     summary verdicts, interactive Leaflet map, tables, all figures
│   ├── tree_check.tsv            the tree checks of all sets in one table
│   ├── topology_ranking.tsv, model_tests.tsv, origin_estimates.tsv
│   ├── split_timeline.tsv, split_timeline_checks.tsv   divergence times per pair, compared across sets
│   ├── goodness_of_fit.tsv, trio_consistency.tsv, trio_time_order.tsv
│   ├── repeat_parameters.tsv     reported values per GADMA repeat at the best likelihood (ridge check)
│   ├── clonality_rbard.tsv       r̄d per population
│   ├── pilot_summary.tsv          (--pilot) runtime, repeat/Godambe convergence, projected full-run cost
│   └── figures/                  origin_psi_tdoa, psi_matrix, diversity_cline, topology_support,
│                                 spread_map_<set>, split_timeline, CI plots (PNG + PDF)
├── tables/
│   └── demorigin_results.xlsx    every reported statistic, one sheet per table (see below)
├── multiqc/                 multiqc_report.html: read trimming (fastp), duplicate marking and samtools stats (reads
│                            route), bcftools stats of the analysis VCF, software
│                            versions, parameters and a methods paragraph; multiqc_data/, multiqc_plots/
└── pipeline_info/
    ├── software_versions.yml     nf-core style: process -> {tool: version}, plus Nextflow and pipeline version
    ├── software_versions.tsv     one row per tool/version, which processes used it, and its citation
    ├── software_methods.md       ready-to-edit methods paragraph (only tools that actually ran) + references
    ├── demorigin_software_mqc_versions.yml   the same versions, collated for MultiQC
    ├── params_<date>.json        every parameter of the run
    └── execution report / timeline / trace / DAG
```

**Excel workbook (`tables/demorigin_results.xlsx`).** A README sheet describes every sheet and its key columns. Sheets: Summary (report conclusions), Run_info (versions, command line, every parameter), Read_mapping, Callable_sites (with `--input`), Genotype_QC_samples, Genotype_QC_populations, QC_site_filters, QC_samples, QC_clone_groups, QC_relatedness, QC_PCA, Population_stats (He, π, θW, Tajima's D), Psi_pairs, Psi_specimen_pairs, Psi_specimen_points, Origin_estimates, DIYABC_claims, DIYABC_histories, DIYABC_runs, Haplotype_specimens, Haplotype_pop_pairs, Haplotype_specimen_pairs, Haplotype_linkage, Topology_ranking, Model_tests, GADMA_runs (units, effective length, runtime, resumes, reused), GADMA_repeats, Repeat_parameters, GADMA_CI_refit, Clonality_rbard, Goodness_of_fit, Trio_consistency, Trio_time_order, Split_timeline, Split_timeline_checks, Pilot_summary, Sensitivity_*, GADMA_parameter_CI, GADMA_demes, GADMA_epochs, GADMA_splits, GADMA_migration, Software_versions, References. Sheets appear only when the step ran. Numbers are stored as numbers, headers are frozen, and every sheet has filters.

**Software versions.** Every module records the versions of the tools and Python libraries it actually used, including GADMA, moments, dadi, demes, numpy, scipy and matplotlib, not just the scripts. These records are merged at the end of the run.

**Maps** are drawn with cartopy from Natural Earth coastlines, land, ocean and borders bundled in `assets/natural_earth` (public domain, 1:50m for regional maps and 1:110m for continental ones), so the report needs no internet access. If the files cannot be read, the maps are drawn without coastlines and the run log says so.

**Reading ψ:** ψ(i,j) > 0 means derived alleles are at higher frequency in *i*, i.e. *i* is farther from the origin. The populations with the most negative mean signed ψ sit nearest the origin.

## Reading the report

The summary is grouped into three blocks:
- **Answers:** origin estimates, best topologies, founder events, dated splits. An answer that carries its own warning is marked ⚠.
- **Caveats that change interpretation:** non-convergence, poor fit, inconsistent sets, mixed samples, reference bias, removed old specimens.
- **Data notes:** QC counts, units, descriptive statistics; collapsed by default.

Each verdict's group is set where the report writes it. A few content-dependent ones (goodness of fit, repeat agreement, dating, clonality, old-specimen sensitivity) are sorted by their wording. A test builds a whole report from `tests/data/report_fixture` and fails if any warning lands among the collapsed notes.

The same grouping is in `summary_verdicts.txt`, `summary_verdicts.tsv` and the Excel `Summary` sheet.
