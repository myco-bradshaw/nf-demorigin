# Changelog

## 1.0.0 (2026-11-06)
- Initial release: bcftools filtering/thinning, SFS construction, GADMA2 topology comparison, psi/TDOA origin, diversity cline, HTML report.

## 1.1.0 (2026-11-06)
- VCF QC stage (site/genotype filters, sample QC, clone correction, mislabel check, PCA, ploidy check).
- --transversions_only, --origin_pops, --sample_coords (per-specimen psi), Tajima D / pi / thetaW per population.
- Excel workbook of all reported statistics (tables/demorigin_results.xlsx).
- Consolidated software versions (yml/tsv) and auto-generated methods paragraph with references.

## 1.2.0 (2026-11-06)
- Outgroup polarisation from genome assemblies, reads or BAMs aligned to the reference (OUTGROUP_ALIGN, ANNOTATE_ANCESTRAL); --ancestral now auto.
- Block-bootstrap spectra: CLAIC for linked SNPs and Godambe 95% CIs for every GADMA best model (GADMA_CI).
- GADMA ancestral-misidentification parameter when polarised.
- Population structure: f3 / outgroup-f3 / f4-D with block jackknife, ADMIXTURE (K CV), TreeMix rooted on the outgroup.

## 1.3.0 (2026-11-06)
Validated against real GADMA 2.0.3 for the first time; fixes from that run:
- GADMA writes the demes graph only when Mutation rate and Sequence length are set, and names it *_demes_code.py.yml. Without a mutation rate the pipeline now passes mu*L = 1 (fit unchanged; graph labelled "scaled").
- GADMA.log uses "All best by ... models" tables: parser rewritten; per-repeat likelihoods now reported (repeat convergence).
- Split fractions off, and continuous epoch sizes tied, so CI parameters match the fitted model.
- GADMA environment split out and pinned (numpy 1.26, moments 1.3.1, dadi 2.4.4, matplotlib<3.8); unpinned installs fail with an h5py/numpy binary error.
Statistical fixes:
- Topologies ranked by Godambe-corrected CLAIC; raw logL differences labelled as uncorrected for linkage.
- CI step checks the fit is at an optimum (gradient, Hessian); invalid variances are NaN instead of zero-width CIs.
- Per-population call-rate filter (--min_pop_call_rate) replaces the global missingness filter.
- Container guard: container runs stop if an image is missing instead of silently using host software; Dockerfiles for python, GADMA and tools.

## 1.4.0 (2026-11-06)
- Model comparison: --model_structures (several GADMA structures) and --test_migration; every topology fitted under every model from one shared SFS; all fits ranked by CLAIC; size-change and migration tests reported as ΔCLAIC on the best topology, recommending the simpler model when not distinguishable; check that the preferred topology is the same under every model; founder events reported as founding size / source size.
- Old-specimen sensitivity (--sample_years, --old_sample_year): diversity, Tajima D (same projected n) and ψ with vs without old specimens, plus a per-specimen DNA-damage proxy (C>T/G>A fraction of private singletons); --exclude_before for a full rerun without old specimens.

## 1.4.1 (2026-11-06)
- CLAIC is used for ranking only when every fit in the comparison converged (its penalty is meaningless away from an optimum); otherwise ranking falls back to GADMA AIC and says so. Earlier versions could rank unconverged fits on an arbitrary penalty.
- DNA-damage proxy now reads the site-QC VCF before transversion filtering and LD thinning (previously it could see no C>T/G>A sites or private singletons and reported false "robust" results).
- Warning when bootstrap spectra are fewer than 3x the model parameters (200 recommended for 1,2,2 models).

## 1.5.0 (2026-11-06)
- Time comparability across population sets: BUILD_SFS records the fraction of the genome each SFS represents (polarisation × this set's projection filter). Each GADMA fit gets L × that fraction, so all sets share one time scale. New `--callable_length` (with `--mutation_rate`) gives absolute times; with no mutation rate, times are in relative units comparable across sets. `--sequence_length` (one L for all sets) is kept as legacy and labelled not comparable. New divergence-time table and figure across sets, with CI-overlap checks for pairs fitted in more than one set.
- `--pilot`: first set × given topology × 1,2,2 model at real settings. Reports GADMA runtime, repeat convergence, Godambe convergence, parameters at bounds, bootstrap sufficiency and the projected cost of the full run. GADMA wall-clock runtime is now recorded for every fit (GADMA_runs sheet).
- Old-specimen sensitivity: per-specimen ψ on all SNPs vs transversions, flagged two-sided because damage pulls toward the source. Per-specimen TDOA origin shift when that specimen is dropped. Paired block-bootstrap standard errors and z for the Tajima's D and diversity shifts.
- Clone detection robust for low-coverage / damaged specimens: transversion-based distances, re-scoring of low-overlap pairs on all sites, and unresolved pairs reported.

## 1.5.1 (2026-11-06) — code review clean-up
- One definition of "repeats reached the optimum" everywhere (within max(1, 0.1% of |logL|) of the best); the ranking table and pilot previously used different rules (1% and 1 unit).
- Recomputed log-likelihood is computed on the folded SFS when ancestral misidentification was fitted (the demes graph does not carry it), matching GADMA_CI.
- GADMA runtime and units are recorded even when GADMA writes no demes graph.
- Old-specimen sensitivity: says "nothing to compare" when no specimen is older than the threshold (previously "robust"); ψ changes involving populations with < 3 modern specimens are listed but not flagged.
- Warnings for inconsistent unit settings (--mutation_rate without a length; --callable_length without --mutation_rate; both lengths; legacy --sequence_length).
- Report wording: verdict sentences no longer run warnings into the topology sentence; founder events name ancestral demes as such.
- Single version source (bin/demorigin_version.py); tests/check_consistency.py checks params/config/schema agreement, versions, module stubs/environments and pyflakes.
- Container guard no longer demands the tools image for --pilot; help text points to README; unused imports and dead code removed.
- Container images are set at configuration time (no more "Access to undefined parameter python_container" warnings); defaults are empty strings.

## 1.7.0 (2026-11-07)
- Convergence history survives resumes: before each resume the checkpoint's per-repeat eval_file / GADMA_GA.log are archived (once per checkpoint state) and copied to `<fit>_gadma/resume_history/`; traces, stall gaps and the stopping-rule suggestion use the whole run, and the plot marks resumes.
- Finished GADMA fits are kept under their input fingerprint (`--gadma_keep_finished`, default true) and reused when a task is rerun with identical inputs (e.g. after changing `--max_cpus`, editing the wrapper or cleaning the work directory). The fingerprint now includes the GADMA version.
- Expensive steps are no longer rerun needlessly under `-resume`: GADMA_CI takes only GADMA's exported model files, compared by content (`cache 'deep'`), instead of GADMA_SUMMARIZE's copy, so summary/report changes and reused fits do not rerun it; CPU counts reach GADMA, GADMA_CI and GADMA_CI_REFIT via `beforeScript` (not hashed), so changing `--max_cpus` reruns nothing. Model evaluations in GADMA_CI run in parallel over the task's CPUs (identical results; ~2x faster on 2 CPUs).
- GADMA wrapper: a killed attempt stops GADMA's worker processes too (they kept running as orphans), and records its runtime and resume count even when killed before its first checkpoint.
- Fallback CIs (`GADMA_CI_REFIT`, `--ci_refit`): for each set's best model without complete Godambe CIs, local re-optimisation and Godambe at the new optimum, else bootstrap refits on block-bootstrap spectra. Every interval records its method (`ci_method`); bounds hit by the refits are flagged; the split timeline uses the re-optimised point. Refits that hit the iteration cap are reported (intervals probably too narrow); finished refits are stored under `gadma_checkpoints/ci_refit/` and reused for identical inputs.
- Parameter-level repeat convergence: repeats reaching the best likelihood are compared on divergence times, present-day sizes and founding fractions; > 25% disagreement is reported as a likelihood ridge (`repeat_parameters.tsv`, sheet `Repeat_parameters`).
- Clonality / mating system (`CLONALITY`): r̄d per population over all loci and between unlinked loci (different contigs or > `--clonality_block_bp` apart), permutation p-values, block-jackknife CIs; flagged populations that are also inferred to be bottlenecked get a specific warning.
- Fixed a mangled comment on `skip_ci` in nextflow.config; the `debug` profile uses afterScript so it does not override the CPU export.
- Report: split-time verdicts quote the re-optimised point estimate when the CI came from the refit (it is the centre of the interval); `repeat_parameters.tsv` lists untestable sets with the reason instead of omitting them.

## 1.6.0 (2026-11-07)
- Long GADMA fits survive kills and time limits: bin/gadma_checkpointed.sh copies the GADMA state every --gadma_checkpoint_minutes to --gadma_checkpoint_dir (fingerprinted by inputs; never overwritten by a copy with less progress; removed on success), and a retried or -resume'd task continues with GADMA's own resume. GADMA tasks retry up to --gadma_max_retries times. Runtime is cumulative across attempts; resumes are counted.
- -profile slurm (one job per fit; --slurm_queue, --slurm_options, --slurm_queue_size).
- GADMA stopping rules exposed: --gadma_stuck_generations, --gadma_global_maxiter, --gadma_local_maxiter.
- Convergence traces for every fit (best logL so far vs time per repeat, from eval_file / GADMA_GA.log): figure for each set's best fit, "still improving at the end" warning, and a pilot suggestion for --gadma_stuck_generations from the longest productive pause.
- Goodness of fit for every best model: Anscombe residuals (fraction of cells beyond ±3; good / moderate / poor), observed vs model marginal SFS per population, moments joint-SFS residual plots, singleton-excess warning.
- Cross-trio consistency: rooted triplets of every set's best topology combined with BUILD; supertree when compatible, conflicting triplets named (direct and leave-one-out), re-check with well-supported topologies only, and cross-set divergence times checked against the supertree's nesting.
- Report: per-run figures looked up by exact run id (a plain glob could pick the _nomig variant's figure).
- Convergence plots keep every repeat in view (a repeat stuck far below the best was clipped off the axis), and a repeat that had already finished before a resume is shown at its final value instead of being dropped.
- Split timeline: "topologies differ" is only noted when the sets resolve the populations they share differently (different sets always have different trees). Supertree multifurcations are explained in the verdict.
- Report: TSV/table writers accept rows with different columns (crashed on per-population fit columns).

## 1.8.0 (2026-11-07)
- Optional GATK4 variant calling from reads or BAMs (`--input` samplesheet + `--reference`, instead of `--vcf`): fastp trimming → bwa-mem2 → MarkDuplicates (all units of a sample together) → HaplotypeCaller GVCF → GenomicsDBImport + GenotypeGVCFs in one job. The cohort VCF then goes through the existing VCF QC, whose GATK hard filters apply unchanged. New `subworkflows/local/variant_calling.nf`, ten modules, `containers/Dockerfile.calling` (`--calling_container`).
- Samplesheet: `sample,population,fastq_1,fastq_2,bam,is_historical,year`; several rows per sample (lanes/libraries) are merged; BAM rows keep their alignments with read groups rewritten. Relative paths resolve against the samplesheet's folder. The popmap and, without `--sample_years`, the sample-years table are built from it; `is_historical` blank → `year < --old_sample_year`.
- Historical specimens: overlapping pairs are merged by fastp (each molecule mapped once, as a fragment), and `--damage_mask_bp` (3) bases at both read ends are masked (bamUtil trimBam) before calling, so deamination cannot become C→T/G→A SNPs.
- Mapping QC (`BAM_QC`, `MAPPING_SUMMARY`): mapping and duplicate rates, non-duplicate depth, fragment length and C→T/G→A damage profiles measured before masking; flags poorly mapping or shallow samples, historical samples without damage (possible modern contamination) and "modern" samples with damage (possible mislabel). Shown in the report (new "Read mapping and variant calling" section and verdicts), the `Read_mapping` Excel sheet and the methods text.
- `-profile test_calling`: simulated reads (`tests/make_reads_test.py`): 3 populations × 4 samples, two damaged historical samples (one flagged, one by year), one sample on two lanes; truth genotypes included.
- `GADMA_INFERENCE` takes the population names from the workflow (popmap or samplesheet) instead of reading `--popmap` itself; `PREPARE_DATA` receives the sample-years table as a channel.

## 1.9.0 (2026-11-07)
- **Fix — duplicate marking across libraries:** every unit of a sample was given the same read-group library, so MarkDuplicates also removed reads of *different* libraries that happened to share coordinates (frequent with short museum fragments). New samplesheet `library` column; duplicates are marked within libraries only (blank = one library per sample, e.g. several lanes).
- **Fix — absolute units with thinning / transversions-only:** these remove SNPs but not invariant sites, yet GADMA's length used the full callable genome, so with the default thinning and `--callable_length`, θ, Ne and absolute times came out too small by roughly the thinning factor. `BCFTOOLS_FILTER` now records the share of SNPs kept (`snp_subsample`, filter log + VCF header), BUILD_SFS carries it, and the GADMA module scales the absolute-units length by it (relative units unchanged, so their fits are not redone).
- Existing GVCFs as input: samplesheet `gvcf` column (indexed if needed) goes straight to joint genotyping (`GVCF_PREPARE`).
- Callable sites from the GVCFs (`CALLABLE_SITES`): joint / per-population / per-sample callable bp under the VCF QC's depth, GQ, call-rate, max-depth and missingness rules. With `--input --mutation_rate` and no length given, it is the genome-wide callable length for absolute units; it also gives diversity per callable bp.
- Genotype QC (`GENOTYPE_QC`, `--skip_genotype_qc`): mixed/contaminated samples from heterozygote allele balance vs its binomial expectation (per-callable-bp robust outlier; `--ab_min_depth`, `--ab_max_excess`); reference bias from Spearman correlations of divergence-from-reference with reference-allele share at hets, missingness and mapping rate (old specimens excluded); π per callable bp. Report section + verdicts, including a warning when an origin estimate points at the population closest to the reference while bias is detected, and when per-bp diversity orders populations differently from the cline's per-SNP measure. Excel: `Callable_sites`, `Genotype_QC_samples`, `Genotype_QC_populations`; GADMA_runs gains `sfs_snp_subsample`, `genome_callable_length`, `callable_length_source`.
- Damage masking per sample (`--damage_mask_bp auto`, default; `--damage_mask_threshold` 0.01, `--damage_mask_max` 10): the mask covers each sample's measured damage tail at both molecule ends, for every sample (an unlabelled old specimen is masked; an undamaged historical one is not trimmed). A number keeps the old fixed behaviour for historical samples. Masks are listed in the report and Read_mapping sheet (with read-level mismatch rate vs the reference per sample and population).
- Test data: PCR duplicates, a two-lane single library, a historical sample with two libraries, and a contaminated sample (25% of another individual).

## 1.9.1 (2026-11-07)
- **Fix:** `--damage_mask_bp 3` on the command line failed validation (Nextflow passes numbers as integers; the schema only accepted strings). It now accepts a number or `auto`.
- **Fix:** shared input readers. `read_popmap`, `read_years`, `open_any` and `median` had drifted apart in 7 scripts; in particular the genotype QC ignored a sample-years table that the old-specimen analysis accepted (tab-separated `.txt`, `sample_name`/`Year` columns), so old specimens silently entered the reference-bias test. All scripts now import `bin/demorigin_io.py`; a malformed popmap line is an error everywhere.
- **Fix:** BAM inputs keep their read groups. Only SM is rewritten, a missing LB becomes the sample name and untagged reads get a read group; before, every BAM was collapsed into one library, so a multi-library BAM had duplicates marked across libraries. A samplesheet `library` still forces one library.
- A sample's BAM QC, damage masking and HaplotypeCaller no longer wait for every other sample's trimming: its trimming reports are grouped as soon as its own FASTQ units are done (count known from the samplesheet).
- Merged read pairs are mapped in their own read group and their duplicates re-marked by both molecule ends (`bin/dedup_merged.py`, inside MARKDUPLICATES); MarkDuplicates' 5′-only rule discarded independent molecules sharing a start. Read-mapping table and Excel report merged-fragment duplicates both ways.

## 1.10.0 (2026-11-07)
- **Tests and CI:** `tests/unit/` (39 pytest tests on synthetic data with known answers), `tests/run_stub_matrix.sh` (12 stub runs over non-default switches plus 4 inputs that must be rejected with the right message), `tests/check_truth.py` (a real `-profile test_calling` run checked against the simulated truth: recall/precision, concordance, damage SNPs, duplicate rates, masks, historical samples kept, mixture flag, reference bias, π per bp, callable fraction), and `.github/workflows/ci.yml` (lint + unit + stub matrix on every push; the real run weekly / on demand). `check_consistency.py` also checks that module conda environments match their container environment.
- **Diversity cline on π per callable bp** (`--input`): when every cline population has it, DIVERSITY_CLINE fits the cline on GENOTYPE_QC's π per callable bp instead of per-SNP heterozygosity; the summary (`cline_statistic`), report verdict and figure say which was used.
- **`--exclude_mixed`:** the mixture check also runs in the sample QC (`MIXTURE_QC`, before the final filter, on per-sample callable bp from a light `SAMPLE_CALLABLE` pass over the GVCFs); with the option, flagged samples are dropped from all of this run's analyses and listed in the report. Default: report only.
- Test profile: `max_sample_missing 0.6`. The automatic damage mask removes ~25% of a historical sample's bases, which pushed one test specimen just over the 0.5 missingness limit.

## 1.11.0 (2026-11-07)
- **Supplied BAMs/GVCFs are checked against `--reference`** at the start (`bin/check_contigs.py`): contig names and lengths must match, and a GVCF must hold one sample. A mismatched build stopped the test run in 13 s with the differences listed, instead of failing late in GenomicsDB or giving wrong genotypes when contig names coincide.
- **Dating with rate uncertainty:** `--mutation_rate_range`, `--generation_time_range`, `--sampling_year` and `--dating_threshold_year` (1492). Each split of each set's best model is dated with an interval covering the fitted CI and both ranges, converted to calendar years, and reported as entirely after, entirely before, or spanning the threshold year (the human-mediated window). Columns in `split_timeline.tsv`; a caveat when no ranges are given.
- **Damage-aware masking** (`bin/mask_damage.py`, `--damage_mask_mode aware` default): within each sample's damage tail, only T on reference C (5′) and A on G (3′ of merged reads) get quality 0, instead of blanking every tail base with bamUtil. Test data: historical-sample missingness 0.51/0.42 → 0.27/0.21 (both now pass the default 0.5 limit), concordance 0.992/0.980 → 0.996/0.989, damage-type false SNPs unchanged (3). bamUtil dropped from the calling environment; the test profile is back to the default missingness limit.
- **Old specimens removed by QC** are listed: sample-QC table `year` column, `old_removed` in the QC summary, and a report caveat.
- **Report summary grouped** into answers (⚠ when they carry their own warning), caveats that change interpretation, and data notes (collapsed); also in `summary_verdicts.txt`/`.tsv` and the Excel Summary sheet.
- Tests: 69 unit tests (dating, contig check, masking, verdict grouping added), 14 stub cases.

## 1.12.0 (2026-11-07)
- **Dates from weak fits are flagged:** every dated split states (⚠ + WARNING) when the best model is not at a likelihood optimum, its CI came from non-converged bootstrap refits, it has no CI, or the GADMA repeats did not reproduce the optimum (`fit_issues` in `split_timeline.tsv`).
- **Monte Carlo dating:** split time drawn from its fitted CI (log-normal), mutation rate and generation time log-uniformly over their ranges; reports the central 95%, median and **P(after `--dating_threshold_year`)** (after ≥ 0.95, before ≤ 0.05, otherwise undecided). Replaces the outer envelope, which compounded extremes. Default sampling year = median collection year of the analysed specimens.
- **Verdict kinds set at the source:** 33 report verdicts carry an explicit kind (answer / caveat / note); content-dependent ones fall back to the wording rules. New `tests/data/report_fixture` (inputs of a real test run) + test: a whole report is built and no warning may land among the collapsed notes.
- **Power study** (`power/`): scenarios for the cubensis hypotheses with your sample design (historical specimens sampled at their collection years, extra missingness, residual damage), msprime simulation, one pipeline run per replicate (`run_all.sh`), and a summary of recovered topology, origin, dating side of 1492 and bottleneck.
- **`--pop_sets auto`:** trios covering every population pair, overlapping for the cross-set checks.
- **Cleanup:** exact version pins for the Python environments (dry-run solves confirmed); `--optical_duplicate_distance` (metrics only — correction to the earlier review, which said it changed which reads are flagged); GATK heap at 80% (HaplotypeCaller) / 70% (GenomicsDB) of task memory, `bin/gatk_oom.sh` turns Java out-of-memory into exit 137 and GATK steps retry twice with more memory; CALLABLE_SITES uses the site filter's own INFO/DP cap over all samples.
- **Found by the first power-study replicates and fixed in the report:** (1) a date from a fit with problems no longer states a categorical conclusion ("would read as … — but only if the fit were reliable"); (2) the topology verdict no longer calls the first-diverging lineage "ancestral": under an American origin the trio (Asia, N. America, S. America) has the same topology as under an Asian one, and the report now says so and points to ψ, the cline and the founder bottlenecks for the origin.


## 1.13.0 (2026-11-07)
Fixes from the full code review:
- **Samplesheet:** `year` / `is_historical` given on only one of a sample's rows now applies to all of them. Before, historical status was decided per row before the year was copied across, so such a sheet was rejected with "rows disagree on is_historical/year". Conflicting `is_historical` values are still an error.
- **Callable length matches the SNP filters more closely:**
  - positions within `--snp_gap` of an indel, and other variant types (multiallelic sites, MNPs), are removed from the callable sites, as the site filter removes their SNPs; read from the raw joint VCF, with the same window bcftools `--SnpGap` uses (checked against bcftools);
  - `--max_missing` counts all samples including the outgroup, as bcftools F_MISSING does for the SNPs;
  - with `--skip_qc` the callable sites drop the genotype-depth/GQ rules and the depth cap too, since the SNPs get neither (warning).
- **Site-quality filters reported:** QUAL and GATK hard filters remove SNPs but no invariant sites, so if those SNPs were real, absolute sizes and split times are too small by the share removed (dates too recent). The share is in `callable_sites.json` and the report (a caveat at ≥ 5%). New `--scale_length_by_site_filters` scales the callable length by it; off by default, since the filters also remove false SNPs. Test data: 0.99 kept.
- **π per callable bp:**
  - the numerator now counts a SNP for a population only where that population passes `--min_pop_call_rate` (and `--max_missing`), the rule its callable bp uses;
  - the per-population callable bp now pass the depth cap and indel mask.
  - Before, the numerator took every SNP and the denominator skipped the depth cap. Test data: P0 0.00448 → 0.00436, P1 0.00242 → 0.00239, P2 0.00457 → 0.00448. The inflation grows with a population's missingness, so it could reorder the cline.
- **Mixture verdict consistent with `--exclude_mixed`:** the genotype QC reuses the sample-QC mixture flags instead of repeating the outlier test on the reduced cohort, which could flag new samples that stayed in.
- **Damage masking:**
  - the default (`aware`: T on C / A on G) is allele-asymmetric in principle. On the test data the effect was not measurable: the historical samples' reference share at true transition hets was 0.501, against 0.529 at transversions;
  - the alternative `--damage_mask_mode symmetric` masks every read at reference C/T (5′) and G/A (3′) tail positions, so both alleles lose the same evidence. On the test data it cost the historical samples heterozygote recall (0.93 → 0.88) and ~5 points of missingness, so it is an option, not the default;
  - new genotype-QC check: the historical vs modern samples' reference share at transition vs transversion hets (difference-in-differences, so mapping bias cancels). The report warns when old specimens show a transition reference excess (> 0.02, z > 3) and points to `symmetric` or `--transversions_only`. Test data: −0.043 (no signal). Per-sample columns are in `genotype_qc_samples.tsv`.
- Checked and unchanged: callable depth already uses each reference block's MIN_DP, as GATK does when it builds a site's INFO/DP (verified on the test GVCFs).
- Tests: 86 unit tests (indel windows, survival, outgroup missingness, π call rate, mixture reuse, transition excess, symmetric masking); stub matrix adds year-on-one-row (must pass) and conflicting is_historical (must fail).

## 1.14.0 (2026-11-09)
From the second full review:
- **Every SNP for the spectrum-based analyses.**
  - The SFS, GADMA, ψ, the diversity cline, Tajima's D and the old-specimen check now use the unthinned VCF. Their block bootstraps and CLAIC account for linkage, so thinning only discarded data (one SNP per 10 kb is at most ~4,700 SNPs on a 47 Mb genome).
  - `--thin_window` now builds a separate LD-thinned set for ADMIXTURE, PCA, TreeMix and the clonality test.
  - `--thin_all` restores the old behaviour. In absolute units only the transversions-only share now scales the length.
- **ψ, cline and old-specimen block bootstraps resample genomic blocks** of fixed length (`--psi_block_bp`, 1 Mb) instead of 500-SNP blocks, whose genomic span varied with SNP density. This replaces `--block_size`.
- **Founder events need growth:** a population founded small is called a founder event only if it grew ≥ 1.5-fold afterwards in the best model. A population that is small throughout is reported as such. The power study scores it accordingly.
- **Diversity-cline origin uncertainty:**
  - an exact permutation test (diversity values shuffled among populations);
  - a block bootstrap of the origin (`diversity_cline_bootstrap.tsv`) with nearest-population support;
  - leave-one-population-out shifts.
  - The report marks the cline origin as weak evidence when these fail. Test data: p = 0.025 over all 120 orderings, 100% bootstrap support.
- **Museum-sample bias of the split times (`MUSEUM_BIAS`, new):**
  - a parametric bootstrap of each set's best model: msprime with the real collection years, refits that treat every sample as contemporary (as GADMA does), and contemporary controls;
  - the report gives dates and P(after the threshold year) corrected for collection times next to the uncorrected ones, and flags specimens older than their population in the model.
  - Validated on a known model: bias 1.03 when specimens are ≤ 116 generations old, 0.72 (the split looks 28% too recent) when they sit near a 600-generation split.
  - Real test run (three populations, specimens up to 38 generations old against a ~5,400-generation split): bias 0.985, a 1.5% correction, as expected for specimens that young relative to the split.
  - Converts year-unit GADMA models to generations, simulates linear size changes as 20 constant steps, and adds `--museum_bias_maxiter` (30) to bound the refit cost.
  - Needs absolute units, collection years and a generation time. Adds msprime 1.3.3 / tskit 0.5.8 to the GADMA environment.
- **README:** the final filter's `--max_missing` is off by default (the text said 0.2).
- `bin/museum_bias.py` and `bin/structure_io.py` were not executable (exit 126); a unit test now checks every script in `bin/`.
- Tests: 93 unit tests; stub matrix adds absolute units with collection years, and `--thin_all` on the calling route.

## 1.15.0 (2026-11-10)
User helpers in `scripts/` (Python standard library only):
- **`demorigin_setup.py`** — guided setup.
  - Checks Java, Nextflow, conda/mamba, Docker, Singularity/Apptainer, SLURM, CPUs, memory and disk, with install hints.
  - Asks about the data, dating, software and compute, and checks the inputs against each other: coordinates for every population; outgroup and `--pop_sets` names; the samplesheet rules; popmap names in the VCF.
  - Writes a run folder: `params.json`, `demorigin.config`, `run_demorigin.sh`, `submit_slurm.sh`, `build_containers.sh`, `test_setup.sh` and `answers.json`. `--answers … -y` replays a setup non-interactively.
- **`make_samplesheet.py`** — `reads`, `vcf` and `check` subcommands.
  - `reads`: a samplesheet from a reads folder and a metadata table. It pairs mates; finds lanes, BAM/CRAM and GVCF; matches samples by name prefix with a boundary; takes the year from collection dates; uses optional library patterns.
  - `vcf`: a popmap and sample_years from a VCF's sample names.
  - Both write population centres and specimen coordinates.
  - `check` applies the pipeline's samplesheet rules before launch.
  - `--alias-col` (e.g. a catalog-number column) matches files whose names carry another ID than the sample name, ignoring case and punctuation (`NY1593935` ↔ `…_NY-1593935_R1`); IDs shared by several samples are not used. `--metadata` takes several tables (e.g. specimens + outgroup). Files left out are listed in `<out>.unmatched.txt`.
- `--input` accepts `.tsv` samplesheets (previously `.csv` only).
- Tests: 101 unit tests (8 new for the helpers); the stub matrix adds a run from a TSV samplesheet made by `make_samplesheet.py`.

## 1.16.0 (2026-11-15)
**Per-sample ploidy** — haploid samples (e.g. monokaryotic cultures) among dikaryotic fruiting bodies:
- **How to mark them.** On the reads route, use a `ploidy` column in the samplesheet (`haploid`/`diploid`; blank = `--ploidy`). On the VCF route, use `--sample_ploidy` (a `sample,ploidy` table). Marking a diploid sample while `--ploidy haploid` is set is an error.
- **Calling:** HaplotypeCaller runs with `--sample-ploidy 1` for those samples, and the mixed cohort is joint-genotyped together.
- **Genotypes:** `VCF_SITE_FILTER` (or `BCFTOOLS_FILTER` with `--skip_qc`) sets their heterozygous calls to missing and makes the remaining calls haploid (bcftools `+setGT` with per-sample subscripts, then `+fixploidy`).
- **Counting:** the allele-count analyses (SFS, GADMA, ψ, diversity, f-statistics, TreeMix, old-specimen check) count each as one chromosome. `MUSEUM_BIAS` simulates each as one chromosome too.
- **Distances, PCA, clone correction and clonality** read a haploid call as the matching homozygous genotype, so all samples share one dosage scale. ADMIXTURE input is diploid-coded with `+fixploidy -f 2`.
- **Per-population call rate (`--min_pop_call_rate`)** now counts genotyped samples (`NS` per population) rather than called chromosomes. For all-diploid data the result is the same apart from half-missing calls.
- **QC:**
  - The genotype QC computes divergence from the reference per called allele, skips haploid samples in the allele-balance check, and leaves them out of the ploidy warning.
  - The sample QC tables gain a `ploidy` column.
  - The run log, filter logs and methods paragraph list the haploid samples.
- `make_samplesheet.py` reads a `ploidy` column (haploid/diploid/1/2/monokaryon/dikaryon) into the samplesheet, and `vcf --sample-ploidy` writes the table. `demorigin_setup.py` passes the table on.
- **`MUSEUM_BIAS` refits no longer stall on slow models.** On a real run, the optimiser stepped into parameter regions where one moments evaluation took 30 s or more, and each step needs one evaluation per free parameter, so the refits ran for hours.
  - Evaluations now stop after 4× the time of the evaluation at the fitted model (at least 10 s) and count as failed.
  - The refit objective evaluates the point itself before its gradient points, so it skips the gradient when the point fails.
- Tests: 8 new unit tests; the stub matrix adds the samplesheet column, `--sample_ploidy` (with and without `--skip_qc`, and with `MUSEUM_BIAS`), and the conflicting-ploidy rejection.

## 1.16.1 (2026-11-15)
From a full code review:
- **GADMA was told the SNPs were unlinked.**
  - Since 1.14 the SFS uses every SNP, but `--linked_snps` still defaulted to false whenever `--thin_window` was set (the default). GADMA therefore ranked the models of each run by AIC as if the SNPs were independent, which favours extra parameters, and it ignored the bootstrap spectra.
  - The default is now true, false only with `--thin_all` (the thinned set in the SFS) or with fewer than 2 bootstrap spectra (with a warning).
  - The pipeline's own topology ranking used the Godambe CLAIC and was not affected. GADMA's choice of each run's best model was.
- **Nextflow strict syntax.** `nextflow lint` reported errors: `for`/`while` loops, several declarations on one line, and closures called as functions.
  - Those constructs are rewritten.
  - Under the strict parser (`NXF_SYNTAX_PARSER=v2`, the planned default), the samplesheet's unit numbering (`++map[key]` on a `withDefault` map) gave every lane of a sample the same number, so the calling route failed with a file-name collision. It is now counted explicitly.
  - The lint now reports no errors, and the stub matrix runs both routes under the strict parser.
- **Refit speed.** The 1.16.0 change that evaluates a point before its gradient points now applies only when evaluations run one at a time (`MUSEUM_BIAS` workers). With a pool (`GADMA_CI_REFIT` on many CPUs) it had doubled the time per step. It had also dropped the failed-point check on the pooled path, which is restored.
- **`--skip_qc` with haploid samples:** the genotype QC reads the unfiltered VCF there, so it now gets the haploid list and treats their calls as haploid. Before, their spurious hets could flag them as mixed.
- The samplesheet `ploidy` column accepts any capitalisation (`Haploid`).
- **Docs:**
  - container tags updated to 1.16.0, with a note that pre-1.14 GADMA images lack msprime (`MUSEUM_BIAS` fails with them);
  - the `--thin_window` and `--linked_snps` descriptions now say what GADMA is given;
  - test counts updated.
- Tests: 111 unit tests; 26 stub runs.

## 1.17.0 (2026-11-15)
- **Relatedness QC (new, `VCF_SAMPLE_QC`).** Siblings, parent and offspring, and sister spores of one fruiting body pass clone correction but share half their genome, which inflates drift in their population's SFS and can mimic a bottleneck.
  - **Estimator:** each pair within a population gets a relatedness on one scale for every ploidy (0 unrelated, ~0.5 first-degree, 1 clones):
    - two diploids: 2 × the KING-robust within-family kinship;
    - a pair with a haploid sample: allele sharing against its expectation on the same sites. The expectation is conditional on each sample's genotype class there, from leave-pair-out frequencies, and calibrated by the median pair.
  - **Why the conditioning:** a first version used a single population baseline. On the test data it made samples whose heterozygous calls were masked look related to everyone. Comparing on the same sites alone did not fix it, because such samples are called mostly where they are homozygous. Conditioning on genotype class makes the expectation exact under unrelatedness.
  - **Thresholds:** `--relatedness_threshold` (0.35) groups related samples. `--remove_relatives` keeps one sample per group (default: report only). Populations with fewer than 4 samples are not assessed.
  - **Outputs:** `relatedness.tsv`, a `related_group` column in `sample_qc.tsv`, the `QC_relatedness` sheet, and a report caveat linked to any founder event inferred for the population. Methods text and KING citation added.
  - **Validated on simulated families:** full sibs 0.50, sister spores 0.47–0.48, unrelated pairs ≤ 0.05. An Oceania-like design (two fruiting bodies plus three sister-spore cultures) flagged exactly the cultures. The test data without relatives flagged nothing (max 0.28, in the most bottlenecked population).
- **Origin search across the antimeridian:**
  - The ψ/TDOA and diversity-cline grids follow the shortest arc of longitude holding the populations. Before, the grid was clipped to ±180°, so a Pacific-spanning set (Fiji at 178° E with the Americas) was searched over the Atlantic and Africa instead of the Pacific.
  - The grid-edge test and the bootstrap longitude intervals are circular. Intervals are reported as [west, east].
  - Report maps are drawn in one frame centred on the populations, and the Leaflet map uses continuous longitudes.
  - Ancestral demes are placed at the circular mean of their descendants' longitudes. An Oceania–Mexico ancestor had been drawn in Africa.
- **Cheaper `MUSEUM_BIAS`:**
  - `--museum_bias_refit times` (default) refits only the split and epoch times, as positive increments over the next-younger time, so the graph stays valid. Sizes and migration stay at the fitted values; the scale still comes from the segregating sites.
  - This fixes a silent problem. Times were previously refitted only if a ±2% nudge kept the graph valid, so when GADMA put two splits at nearly the same time both were left fixed and the bias came from the scale factor alone.
  - On the real test model, four refits went from not finishing in over an hour to 3 min 49 s. `all` refits every parameter.
- Tests: 120 unit tests; 26 stub runs.

## 1.17.1 (2026-11-15)
From a final code review:
- **`--sample_ploidy` tables:**
  - A header row is recognised by its second column (`ploidy`), whatever the first is called. A header like `Sample_name,ploidy` used to stop the run with a misleading error.
  - Haploid entries naming samples the run does not have (not in the samplesheet or popmap) now give a warning and are left out of the haploid list, the log and the methods text. Before, they were silently ignored.
  - The stub matrix had used non-existent names (P1_2, P3_4), so it tested one haploid sample instead of three; the new warning caught this.
- **`demorigin_setup.py`:** relative paths in an answers file are now taken relative to that file. They were taken relative to the directory the script ran from, so moving the run folder broke them.
- **`MUSEUM_BIAS`:** a model with no refittable parameter now fails with a clear reason instead of a Python error.
- **Run scripts:** the generated `run_demorigin.sh` and `submit_slurm.sh` now pass extra options on to the pipeline, e.g. `--pilot --outdir pilot` for a pilot run with the same settings.
- **CI:**
  - pyflakes now covers `scripts/`.
  - `nextflow lint` runs, and Nextflow is pinned to 25.04.6, the version that has the linter and the strict-syntax parser the stub matrix tests.
  - The unit tests install moments, demes and msprime, so the model tests run instead of being skipped.
- **Clean-up:**
  - removed unused imports, the empty `docs/` folder and stray caches;
  - `.pytest_cache` added to `.gitignore`;
  - the help text points to the setup and samplesheet scripts;
  - the README lists `relatedness.tsv` and the `QC_relatedness` sheet.
- Tests: 121 unit tests; 26 stub runs; lint clean; schema defaults match the config for all 93 parameters.

## 1.17.2 (2026-11-16)
**Singularity / Apptainer without Docker.**
- The Singularity route used to need Docker: the generated `build_containers.sh` ran `docker build` and then converted the image.
- New definition files `containers/demorigin-{python,gadma,tools,calling}.def` build the same images directly, from the same environment recipes as the Dockerfiles.
- `containers/build_singularity.sh <folder> [images]` builds them. It uses `apptainer` or `singularity`, whichever is present, tries a plain build and then `--fakeroot`, and keeps images that already exist.
- `demorigin_setup.py`:
  - `build_containers.sh` for singularity/apptainer now calls that script;
  - singularity/apptainer is the suggested profile when present;
  - choosing `singularity` on a machine with only `apptainer` (or the reverse) switches to the one found;
  - Docker is shown as optional in the environment check.
- The pipeline's "no image is set" message gives the Singularity build commands under singularity/apptainer.
- Not built here: this machine has no Singularity and no access to the container registries, so the definition files are untested as builds. A unit test checks that each one uses the same base image and environment file as its Dockerfile.
- Tests: 123 unit tests.

## 1.18.0 (2026-11-16)
From a review of the methodology and code:
- **Genotype mask biased toward heterozygotes at low depth (affects results).**
  - The mask kept genotypes with depth ≥ 4 and GQ ≥ 20. A diploid homozygote needs about 7 reads to reach GQ 20; a heterozygote does not. Low-depth genotypes were therefore kept almost only when heterozygous.
  - Measured on the calling test against the simulated truth: at depth 4–5, 74% of true heterozygotes were kept and 0.3% of true homozygotes. Per-sample heterozygosity was 11–30% too high at 10× (30% in a historical sample).
  - `--min_gt_depth` now defaults to 8: heterozygosity is within 0–7%, for about 10 points more missing genotypes. π per callable bp for the test's large population went from 0.0045 to 0.0039 (simulated 0.004). All 45 truth checks pass.
  - The run warns when the depth floor is below `--min_gq`/3 + 1. The test profile no longer overrides the floor.
  - Rerun analyses made with the old default: the bias depends on coverage, so it differs between museum and fresh specimens and enters the diversity cline, ψ and the SFS.
- **Callable sites:** GVCFs are streamed into compact arrays. Before, each whole-genome GVCF was held as text plus Python lists, gigabytes per sample on a real genome.
- **Clean-up:** the report reuses the origin grid's longitude helper instead of a copy; Dockerfile comments no longer carry stale version tags.
- **Reviewed without changes:**
  - ψ and TDOA follow Peter & Slatkin; the downsampling handles mixed ploidy.
  - The SFS projection and site fractions are consistent with the callable length.
  - The analysis scripts take seconds on the test data, so the run time is in GADMA and the refits.
- Tests: 123 unit tests; 26 stub runs; real runs of both test profiles.

## 1.18.1 (2026-11-17)
- **Singularity build fixed.**
  - The definition files copied the environment recipe to `/tmp` in the image. Apptainer mounts a fresh `/tmp` over it while running `%post`, so the install step could not find the file and every build failed. The recipe now goes to `/opt`.
  - `build_singularity.sh` retries with `--fakeroot` only when a build is refused before it starts, and says whether a failure was a permission problem or a problem inside the image. It had blamed permissions for every failure. Each image's build log is kept next to it.

## 1.19.0 (2026-11-17)
- **Several SLURM partitions** (`conf/clark_slurm.config`), modelled on the Clark University config of another pipeline.
  - Jobs go to `day-long-cpu` by default; GADMA fits, the CI bootstrap refits and the museum-bias refit go to `week-long-cpu`.
  - A job killed for time or memory (exit 104, 130–145, 175–177) is retried one tier up with more memory and time: day → week → `bio`.
  - CPUs, memory and time are set per job. Requests stay within 120 GB off `bio` and 62 CPUs on it, and times stay just under each partition's limit.
- **Setup script:** a new question picks one partition or the tiered scheme.
  - It offers the tiered scheme when `sinfo` lists the three partitions.
  - For that scheme it copies the file into the run folder, includes it from `demorigin.config`, leaves `max_*` out of `params.json`, and puts the head job on `bio` with 2 CPUs and 90 days.
- Checked with stub runs of both test profiles under the new config, where every process got its intended partition and resources. A toy workflow checked the retry tiers (day → week → bio; GADMA week → bio over 4 attempts).
- **Setup reuses images** already in the run folder's `images/` from an earlier version (the containers did not change in this release), so an update does not force a rebuild.
- Tests: 125 unit tests; 26 stub runs; `nextflow lint` clean.

## 1.19.1 (2026-11-17)
- **GADMA image build fixed.** dadi 2.4.4 has no Linux wheel on PyPI, so pip compiles it, and the image had no C compiler ("No such file or directory: 'gcc'"). The GADMA definition file and Dockerfile now install `gcc` and `libc6-dev` before the environment. apt runs with `APT::Sandbox::User=root`, so it works in unprivileged and fakeroot builds.
- `build_singularity.sh` prints the error lines from the build log when a build fails inside the image.
- `-profile conda`: building the GADMA environment needs `gcc` on the PATH for the same reason (`module load gcc` on most clusters).
- Tests: 126 unit tests.

## 1.19.2 (2026-11-17)
- **Nextflow 26.04 and later.**
  - With the syntax parser that became the default in 26.04 (v2), command-line values arrive as text: `--max_cpus 4` is `"4"`, so validation failed ("Value is [string] but should be [integer]"), and `--x false` would have counted as true.
  - `run_demorigin.sh`, `test_setup.sh` and, through them, `submit_slurm.sh` now set `NXF_SYNTAX_PARSER=v1`, which keeps numbers and true/false. Numbers in the params file keep their type under either parser.
  - When a number or true/false option still arrives as text, the run stops at once and names the options and both remedies, instead of nf-schema's bare type error.
  - `main.nf` no longer uses `return` in the workflow body, which 26.10 refuses to compile, and channel factories are written `channel.` (deprecated `Channel.`).
- Checked on Nextflow 26.04.0 and 26.10.6:
  - stub runs of both test profiles under parser v1 with command-line options, and of the test profile under v2 with a params file;
  - the new error under v2;
  - `nextflow lint` with no errors.
  - On 25.04: the 26 stub cases and 126 unit tests.

## 1.19.3 (2026-11-20)
- **Report failed on compute nodes without internet.**
  - cartopy downloads its Natural Earth map data the first time a map is saved. On a node without internet that download failed inside matplotlib's `savefig`, after the point where a missing map package falls back to plain axes, so `REPORT` stopped with a traceback ending in matplotlib's drawing code.
  - The pipeline now bundles the Natural Earth land, ocean, coastline and border shapefiles (public domain; 1:50m and 1:110m, 5 MB; `assets/natural_earth`). `REPORT` stages them, and `make_report.py --map-data` points cartopy at them.
  - Map data are read before the figure is drawn, with a 20 s network timeout. If they are still unavailable, the maps are drawn without coastlines and the log warns once, instead of the run failing.
  - Regional maps (under 60° across) use 1:50m, so islands such as the Antilles are drawn; continental ones use 1:110m.
- Tests: 127 unit tests, including maps drawn with downloads refused (with the bundled data, and the fallback without it); 26 stub cases; lint clean on Nextflow 25.04 and 26.10.

## 1.19.4 (2026-11-25)
- **Mapping failed for SRA downloads.**
  - Reads from `fasterq-dump` / `fastq-dump` with read IDs are named `@SRR123.45.1` in read 1 and `@SRR123.45.2` in read 2. bwa-mem2 strips `/1` `/2` but not these suffixes, so it stopped with "paired reads have different names".
  - `BWAMEM2_MEM` now compares the first read names of a pair:
    - same: mapped as before;
    - differing only by a mate suffix (`/1` `/2`, or `.1` `.2` after a spot number): the suffixes are removed as the reads are streamed into bwa-mem2. Both files are tested with `gzip -t` first, since a damaged file would otherwise just end early;
    - differing otherwise: the run stops, saying that the two files of a pair must list the same reads in the same order.
  - Tested with bwa-mem2 2.2.1 on SRA-style, Illumina-style and `/1` `/2` names, all mapping as proper pairs to the same result, and on a pair shifted by one read, which stops with the message.
  - The task script changed, so `-resume` remaps every unit.

## 1.19.5 (2026-11-26)
- **ADMIXTURE stopped on SNPs with no ingroup genotypes** ("detected that all genotypes are missing for a SNP locus").
  - The outgroup is removed just before ADMIXTURE. Sites called only in the outgroup are then empty, and sites where only the outgroup differs are invariant.
  - PLINK now drops both (`--geno 0.999 --mac 1`), after removing the outgroup.
  - The run log reports the samples and SNPs that go into ADMIXTURE. Fewer than 100 SNPs stops with a message suggesting a smaller `--thin_window`.
  - A failing K prints the end of ADMIXTURE's log in the error, instead of leaving it in the work folder.
  - Tested with PLINK 1.9 on a VCF with an outgroup-only site and an ingroup-invariant site: both were removed and nothing else was.
- `-resume` reruns only ADMIXTURE and the steps after it.

## 1.20.0 (2026-12-04)
- **New: separate introductions** (`INTRODUCTIONS`, in the structure step; `--skip_introductions`, `--introductions_bootstrap 100`). Asks, for each region, whether it holds one lineage or several. Uses the analysis VCF (all SNPs) with genomic-block resampling.
  - **Sample tree:** neighbour joining on the allele-sharing distance between samples, rooted on the outgroup. Per region it reports:
    - the number of clades holding only that region's samples;
    - the share of bootstrap trees that split the region;
    - the *split support*: the support of the best-supported clade joining some, not all, of its samples with others (≥ 0.95 strong, ≥ 0.70 moderate evidence for more than one lineage).
    - It is repeated on transversions only.
  - **Source of each sample:** outgroup f3 to every region, the closest other region tested against the next with f4 (block-jackknife z), and samples closer to another region than to their own flagged.
  - **Report and workbook:** a section with the tables and the tree figure, one verdict per region and a caveat listing the flagged samples. Sheets `Introductions`, `Introduction_clades` and `Sample_sources`, plus a methods sentence with references (Saitou & Nei 1987; Patterson et al. 2012).
  - **Validated** on msprime simulations: a region founded from two sources split with 100% support, with every sample assigned to its true source; a region founded once was one lineage (split support 0.06). Takes 20 s and 0.7 GB for 500,000 SNPs × 42 samples with 100 bootstraps.
- Tests: 130 unit tests (3 new); stub matrix and lint unchanged.

## 1.21.0 (2026-12-04)
- **Dating each introduction.** When a region holds more than one lineage on the sample tree (moderate or strong evidence), each of its clades becomes a lineage (`<region>_L1`, `_L2`, …).
  - **Source:** the population (region, or lineage of another split region) that most of its samples share most drift with, by outgroup f3 recomputed with the lineage labels.
  - **GADMA fit (`LINEAGE_DATING`):** each lineage with at least `--lineage_min_samples` (3) samples is fitted with its source as a two-population model. The default structure, `--lineage_structure 1,2`, has a founding epoch after the split, so a bottleneck is not read as time. Same SNPs, units, bootstraps, Godambe CIs and GADMA settings as the main fits.
  - **Dates:** the split is dated like the main splits (generations, years, calendar years, P(after threshold)).
  - **Oldest-specimen bound:** the oldest collection year of the lineage's specimens is a hard limit, and the report says whether the fitted date is consistent with it, bounded by it, or in CONFLICT (the whole interval after the oldest specimen).
  - **Outputs:** `introductions_lineages.tsv`, `_lineage_popmap.txt` and `_lineage_sets.txt`; fits under `gadma/lineage_<source>-<lineage>/`; `report/lineage_dates.tsv`; sheets `Lineages` and `Lineage_dates`; one verdict per lineage, and a note that a split from an unsampled source makes the introduction younger.
  - `--lineage_dating false` turns it off. The museum-bias correction is not applied to lineage fits.
- `BUILD_SFS` takes a per-run projection (lineage sets always use `auto`). The main sets are unchanged and keep their cache.
- **Tested:**
  - the whole dating step on the two-introduction simulation, with real GADMA 2.0.3: both lineages were fitted against their true sources and dated at 237 and 240 generations (true 200 and 150) with deliberately minimal GADMA settings;
  - the report's dating and oldest-specimen checks on those fits;
  - a stub lineage set in the stub runs;
  - unit tests for the lineage definition, sources, year bounds and relabelled popmap.

## 1.21.1 (2026-12-15)
- **Container runs used 1 CPU in GADMA, GADMA_CI, GADMA_CI_REFIT and MUSEUM_BIAS.**
  - Cause: these steps read their CPU count from `DEMORIGIN_CPUS`. `beforeScript` sets it on the compute node, kept out of the task script so `--max_cpus` does not change the task hash. But Docker, Singularity and Apptainer start with a cleared environment, so the variable never reached the container, and the scripts fell back to 1.
  - Effects: GADMA ran its repeats one after another (`Number of processes: 1`). The CI refits fitted 20 bootstrap spectra serially; on the *P. cubensis* data, one refit task ran over 5 days on 1 of its 16 CPUs.
  - Fix: `nextflow.config` now sets `docker.envWhitelist`, `singularity.envWhitelist` and `apptainer.envWhitelist` to `DEMORIGIN_CPUS`. Results are unchanged; only speed.
  - Cache-safe: the setting is not part of the task hash, so `-resume` keeps every finished task. A test task run without and then with it was cached on the second run. GADMA's checkpoint fingerprint already ignores the process count, so finished fits are still reused.
  - Existing run folders on 1.21.0 or older: add the three `envWhitelist` lines to the run's `demorigin.config` instead.
  - Tested with a stand-in `singularity` that passes only what Nextflow hands it, as the real one does: the task saw `DEMORIGIN_CPUS=1` before the fix and the task's CPUs after it. A unit test checks that every module reading `DEMORIGIN_CPUS` sets it in `beforeScript`, and that all three engines pass it in.

## 1.22.0 (2026-12-17)
General-purpose release: any organism, any populations, any cluster, chosen at run time.
- **`--populations`**: the populations to analyse, as `'A,B,C'`, a file of names, or a populations table. The outgroup is always kept. Unknown names stop the run with the list of populations present; fewer than two ingroup populations is an error. The log lists the populations analysed and left out. On the reads route, samples of unselected populations are not mapped or called.
- **`--exclude_samples`**: samples to leave out (`'S1,S2'` or a file), without editing the popmap or samplesheet. Unknown names give one warning.
- **Populations table** (`assets/populations_template.csv`): `population,include,latitude,longitude,role,origin`. It can replace `--pop_coords` (coordinates are written from it). Its outgroup and origin columns are checked against `--outgroup_pop` and `--origin_pops`, and a mismatch stops with the exact values to give.
- **No study-specific defaults.** `--dating_threshold_year` is optional (it was 1492): without it, splits are dated but not compared with a year, and the report no longer mentions one. Report wording is neutral ("after / before {year}").
- **Any SLURM cluster's partitions.** `conf/slurm_tiered.config` replaces `conf/clark_slurm.config` (which now includes it, so existing run folders keep working). Partitions and their hours are settings, `--slurm_queues 'short,long,unlimited'` and `--slurm_hours '23,143,1440'`, with Clark University's as defaults. Times are capped at each tier's hours.
- **Setup script:** lists the populations in your data and asks which to analyse and which samples to leave out; asks for an optional threshold year; the `tiered` scheme asks for your three partitions and their hours and puts the head job on the third. Answers files with `slurm_scheme: clark` still work.
- **`assets/params_template.yml`**: a commented params file covering every common choice.
- **README:** new *Adapting to your data* section; generic examples. `power/scenarios.yml` is marked as a worked example, and its `threshold_year` is optional.
- Unchanged: results for the same inputs and settings, task hashes for runs that do not use the new options (so `-resume` keeps finished work), and the containers (the 1.21.x images work; no rebuild needed).

## 1.23.0 (2026-12-18)
- **New: population refinement between runs** (`scripts/refine_populations.py`, `--population_refinement`).
  - The script reads a finished run's introductions and sample QC and splits regions holding more than one lineage into `<region>_L1`, `_L2`, … (moderate evidence or more, `--split-evidence`). It leaves out of the population models lineages and regions with fewer than `--min-samples` (3) samples, counting related samples once, plus regions named in `--drop-regions`. It writes the sample table, refined `--pop_coords` (lineages at the centre of their specimens with `--sample-coords`) and a Markdown account of every change.
  - With `--population_refinement`, GADMA, ψ/TDOA and the diversity cline use the refined populations. QC, structure, introductions and the old-specimen analyses keep the original regions. The run stops early when `--pop_sets`, `--origin_pops` or `--pop_coords` name populations that no longer match.
  - The report lists every change: a summary caveat, a *Population changes in this run* section (with the related samples the QC removed under `--remove_relatives`), `report/population_refinement.tsv` and the sheet `Population_refinement`.
- **Nothing is interpreted until the GADMA repeats agree.** A set's topology, model tests, founder sizes, split times and dates enter the summary only when at least `--min_repeats_agree` (3) repeats reach the best log-likelihood for every fit compared, and the best fit is at an optimum (Godambe, or a re-optimisation that reaches one). Otherwise the summary has one NOT INTERPRETED line per set with the reasons; the tables keep the raw output, marked (`status`, `repeats_agree`, `interpreted`; `support_for_best`: unresolved). Cross-set checks use the converged sets only; lineage dates are gated the same way.
- **Longer, more repeated fits by default:** `--gadma_repeats` 4 → 10, `--gadma_stuck_generations` GADMA's 100 → 200, `--ci_refit_maxiter` 20 → 200. More CPU per fit (10 CPUs per GADMA job; refits take hours per set).
- **Report fixes:**
  - `topology_ranking.tsv` showed CLAIC values of unconverged fits, whose Godambe penalty is meaningless; CLAIC is now shown only where valid, with `claic_penalty` and `claic_valid` alongside. `n_parameters` counted only the parameters the Godambe step could estimate, so it differed between fits of one model; it now counts the model's parameters, with `n_parameters_estimable` separately.
  - Founder rows in `model_tests.tsv` read as tests but were parameter values: `support_for_best` now says whether a size-change test exists, `present_vs_source` (founding size × growth) is added, and `at_bound` flags founding sizes at GADMA's size bounds.
  - `trio_time_order.tsv` was an empty file when the best topologies conflicted; it now says why the check did not run.
- **Origin grid:** while the ψ/TDOA or cline optimum lies on the grid edge, the margin doubles up to `--grid_margin_max` (40°) and the search reruns. An optimum still on the edge is reported as a direction: the origin table's interval cells say why there is none (with the share of bootstrap optima on the edge) instead of a zero-width interval. Two origin estimates on the same edge point are no longer reported as "0 km apart".
- Tests: refinement, gating, grid widening, collapsed intervals; stub matrix with a refinement run and two rejections.
- **Fix: ancestral misidentification was assumed but never fitted.** GADMA 2.0.3 accepts `Ancestral state misid error: True` but its structure models never create the parameter (`StructureDemographicModel` leaves `p_misid` unset), so every fit used the unfolded spectrum without one. With `--ancestral_misid` (the default when alleles are polarized), the summary's residuals and recomputed logL, GADMA_CI (Godambe CIs, the convergence check, CLAIC), the CI refits and the museum-bias step all folded the spectrum, as if misidentification had been fitted. They therefore evaluated the model on a different likelihood surface than GADMA optimised. That can make fits look unconverged ("not at a likelihood optimum") and inflate the re-optimisation gains, since the refit re-optimised on the folded spectrum; how much it did so in a given run is not known without rerunning those steps.
  - Every step now folds only when the fit's model code has `p_misid` (`summarize_gadma.misid_fitted`); the GADMA step's `models` output now includes the moments model code so GADMA_CI can check.
  - The summary records `ancestral_misid_requested` / `ancestral_misid_fitted`; the report says when misidentification was requested but not fitted.
  - **Rerun the CI, refit and museum-bias steps** of earlier runs: their results came from folded spectra. The GADMA fits themselves never folded; a rerun with the same GADMA settings reuses them (`--gadma_keep_finished`), though the new defaults (10 repeats, 200 stuck generations) mean new fits.
- **More repeats until they agree** (`bin/gadma_batches.py`, `--gadma_max_repeats` 30). When fewer than `--min_repeats_agree` repeats reach the best log-likelihood, the GADMA step runs another batch of `--gadma_repeats` (fresh random starts, own checkpoint) and merges it: renumbered repeat folders, merged result tables, the best model overall, `batches.tsv`, each batch's log as `GADMA_batch<k>.log`. Tested on real GADMA 2.0.3 output.
- `--min_repeats_agree` is now a count of independent repeats (3), not also a third of them: with batches added, a share would rise with every batch.
- **Polarization check** in `goodness_of_fit.tsv`: misassigned share of ancestral alleles estimated with the demography fixed, (1 − p) × model + p × mirrored model, and the misfit with the spectrum folded (`p_misid_post_hoc`, `misid_loglik_gain`, `fraction_gt3_folded`, `fraction_gt3_with_misid`, `polarization_signal`). A strong signal adds a caveat to the summary.
- **Where the model misses:** residuals by region of the spectrum (singletons, private, shared low-frequency, shared intermediate, high-frequency derived; share of cells off by > 3 and mean residual, signed data − model) and `misfit_pattern`, which names the worst region and its usual cause. Poor and moderate fits get the pattern in the summary.
- **Founder tests** (`--founder_tests`, default, in the CI refit step, for every set's best model): each population whose size changes after its split is refitted at one size since the split; adjusted likelihood-ratio test (Coffman et al. 2016, `moments.Godambe.LRT_adjust`). `model_tests.tsv` gains `lrt_p` and `lrt_D_adjusted`; `support_for_best` and the summary's founder lines say whether the size change is supported. Checked on simulations: 20-fold growth p ≈ 1e-15, no change p = 0.35. Refits stored before this version are not reused (`REFIT_ALGORITHM` 2).
- **Diversity per callable bp for refined populations:** with `--population_refinement` the cline no longer falls back to per-SNP diversity on the reads route. Each population's per-site diversity over the VCF's SNPs is divided by the callable bp of its original region.
- **Parameter counts explained:** fits of one structure differ in parameter count because GADMA picks each epoch's size dynamics (constant has one size, linear or exponential two), and a migration rate estimated as 0 is not in the exported model. The new `model_shape` column of `topology_ranking.tsv` lists both. On the test fixture, 19, 15 and 11 parameters correspond to 8, 4 and 2 migration rates and different dynamics.
- Unit tests pass on both the CI-pinned versions (Python 3.11, moments 1.3.1) and current ones: 144 (9 new for this part).
- `gadma_checkpointed.sh`: a fit shorter than one checkpoint interval never created its checkpoint folder, so `--gadma_keep_finished` could not store it; the folder is now created before storing.
- **`--max_sample_missing_old`**: a looser missingness cap for specimens collected before `--old_sample_year` (needs collection years). Samples kept only by it are listed in the QC warnings; the old-specimen warning now suggests it.

## 1.24.0 (2026-12-18)
- **New step: temporal signal** (`TEMPORAL_SIGNAL`, `bin/temporal_signal.py`; runs with `--sample_years` and polarised alleles). For each specimen it measures the derived-allele share at transversion SNPs and regresses it on collection year. It reports the slope with a 95% block-bootstrap interval, two date-randomisation tests (all specimens; within populations), the substitution rate per site per year (or its upper bound), and whether the fast or slow end of the mutation-rate / generation-time range is ruled out. Outputs go to `temporal_signal/`, `report/temporal_signal.tsv` and the sheet `Temporal_signal`.
- **New: a default mutation rate.** Without `--mutation_rate`, GADMA fits with `--mutation_rate_default` 2.0e-8 per site per generation (*Schizophyllum commune*, Baranova et al. 2015). Dates use `--mutation_rate_default_range` 3.6e-9–4.1e-8. Runs with a `--callable_length` (or `--input`) and no rate now give times in generations instead of relative units. `--mutation_rate_default 0` restores the old behaviour. The report says when the default was used.
- **New: `--dating_rate`** (auto / temporal / given) chooses which rate dates the splits.
  - auto: the temporal-signal rate when the specimens give a clock (years = t × μ_GADMA / rate; no generation time). Otherwise the rate range, with draws faster than the specimens allow removed.
  - temporal: the temporal-signal rate only.
  - given: the ranges alone.
  - `split_timeline.tsv` and `lineage_dates.tsv` gain `dating_rate`.
- The temporal rate counts only SNPs that pass the callable-length rules (per-population call rate, `--max_missing`). Its callable length is cut to the share of sites where the ancestral state is known. With `--scale_length_by_site_filters` it is corrected for SNPs lost to site-quality filters. The within-population randomisation uses refined populations when `--population_refinement` is given.
- Unchanged: runs that give `--mutation_rate` keep their task hashes for GADMA, CIs and summaries; the report is re-run.

## 1.25.0 (2026-12-18)
- **Fixed: GADMA now fits ancestral misidentification.** Stock GADMA 2.0.3 ignores `Ancestral state misid error: True` for structure models; `p_misid` was never created. GADMA now runs through `bin/gadma_patched.py`, which keeps the request on the model and leaves the rest of GADMA unchanged. On a spectrum with 8% misassigned SNPs, the patched fit estimated `p_misid` = 0.081 and recovered the split time; the unpatched fit halved it.
- **Downstream steps use the fitted `p_misid`.** It is read from GADMA's model code. Steps changed:
  - `GADMA_SUMMARIZE`: the recomputed likelihood applies `p_misid` and matches GADMA's. The polarization check reports the fitted share and any left over.
  - `GADMA_CI` and `GADMA_CI_REFIT`: `p_misid` is a Godambe parameter with its own interval, bounded below 0.5 in refits; founder tests keep it.
  - `MUSEUM_BIAS`: no longer folds.
  - All of these use the unfolded spectrum. Folding remains only for a fit whose `p_misid` value can't be read.
  - Report: a note listing the fitted shares; `p_misid_fitted` in `goodness_of_fit.tsv`.
- **Checkpoints.** The patch is part of the checkpoint fingerprint of fits that ask for misidentification, so unpatched checkpoints are refitted rather than reused. Other fits keep their checkpoints. The refit algorithm version is now 3, so stored refits are recomputed.
- **Temporal signal: read-depth check.** Derived share is regressed on year and log mean depth (block bootstrap). If depth, not time, explains the slope, there is no clock. `--temporal_old_min_depth` leaves out low-depth genotypes of specimens collected before `--old_sample_year`. `temporal_signal_samples.tsv` gains `mean_depth`, `old` and `genotypes_masked_low_depth`. The report notes any depth effect.


## 1.26.0 (2026-12-21)
First release on the nf-core template: prebuilt containers, nf-core modules for the standard steps, population refinement inside the run and a shorter setup. The analyses are those of 1.25.0, except for which GADMA repeat's model is reported and how unconverged fits are ranked (see "Audit before release", which can change results). Runs started with 1.25 should be finished with the 1.25 copy they started with, because 1.26 reruns read trimming and everything after it.

nf-core structure, phase 1 (housekeeping). The science is unchanged.
- **Breaking: `--max_cpus`, `--max_memory` and `--max_time` are gone, as in nf-core pipelines.** Per-task ceilings are now Nextflow's `process.resourceLimits`, set in a `-c` config or a profile (default 16 CPUs, 64 GB, 72 h). A run that still passes them stops with the fix. `demorigin_setup.py` now writes them into `demorigin.config`; rerun it with `--answers answers.json` to update an existing run folder.
- **Breaking: `--damage_mask_bp` is a number.** Leave it unset for the per-sample damage tail (formerly `auto`). `auto` now stops with that advice. nf-core's tooling and nf-schema cannot handle a parameter that is either text or a number.
- **New: `-profile clark`.** Clark University's tiered SLURM settings ship with the pipeline (`conf/clark_slurm.config`). Institutional profiles from nf-core/configs also work (`-profile <institution>`; skipped with `NXF_OFFLINE=true`).
- **Licence:** MIT (`LICENSE`). Also added `CITATIONS.md` and `CODE_OF_CONDUCT.md`.
- **Docs:** the README is now an overview. The rest moved, unchanged, to `docs/usage.md` (running), `docs/output.md` (outputs, the report) and `docs/methods.md` (how each analysis works, validation).
- **Docs: metro map.** The README shows the pipeline as an nf-core-style metro map (`docs/images/`, drawn by `docs/images/metro_map.py`) and its summary follows the map's four stages.
- **nf-core lint can run.** Changes:
  - `manifest` name, homePage, contributors and license.
  - `.nf-core.yml`.
  - Schema: one type per parameter and no null defaults; `$id`; input mimetype.
  - No double-brace template strings in `bin/make_report.py` (the map's tile URL).

nf-core structure, phase 2 (the template). The science is unchanged; the reads route, the variant calling and the museum (old-specimen) analyses work as before.
- **Breaking: Nextflow ≥ 25.10.4** (the nf-core template's utilities need it). CI tests 25.10.4 and 26.04. Nextflow 25.10's preview of strict syntax (`NXF_SYNTAX_PARSER=v2`) drops the params of configs that profiles include; use the default parser there, or 26.04.
- **New: `--refine_populations off | auto | <previous run folder> | <samples table>`** (default `off`). `auto` refines the populations inside the run, from its own introductions and sample QC, before GADMA and ψ/TDOA; a previous run's `--outdir` does the same from that run's files (works with `--pilot`); a samples table is used as it is. Tuned with `--refine_split_evidence`, `--refine_min_samples`, `--refine_drop_regions` and `--refine_keep_regions`. Outputs in `refinement/`. `--population_refinement <table>` still works as the older name. The refinement script moved to `bin/` (`scripts/refine_populations.py` still runs it). GADMA's population sets are now worked out once the population names are known.
- **New: MultiQC report** (`multiqc/multiqc_report.html`): fastp and duplicate-marking metrics on the reads route, software versions, parameters and a methods paragraph with the tools' citations. The demorigin HTML report is unchanged and stays the main result.
- **nf-core template:** `main.nf` follows the template (`PIPELINE_INITIALISATION`, `PIPELINE_COMPLETION`); parameter checks moved to `subworkflows/local/utils_nfcore_demorigin_pipeline`; local subworkflows live in folders (`subworkflows/local/<name>/main.nf`). New standard options: `--help`, `--help_full`, `--show_hidden`, `--version`, `--validate_params`, `--email`, `--email_on_fail`, `--plaintext_email`, `--monochrome_logs`, `--multiqc_config`, `--multiqc_title`, `--multiqc_logo`, `--multiqc_methods_description`. The template's files are tracked on a `TEMPLATE` branch for future `nf-core pipelines sync`.
- **New: `-profile test_full`:** the bundled reads at real settings.
- **Tests:** nf-test pipeline tests (`tests/default.nf.test`, stub) in CI; stub-matrix cases for each refinement mode and its refusals. `nf-core pipelines lint` passes (nf-core-only checks ignored in `.nf-core.yml`).

nf-core structure, phase 3 (modules and containers). The science and the reads route's output are unchanged.
- **No image builds: prebuilt containers.** The pipeline's four environments (python, gadma, tools, calling) become pinned Seqera community images, built from `containers/*.yml` by Seqera's Wave service. `assets/containers.json` lists them, and `conf/containers_<engine>.config` hands them to the steps; `-profile singularity` / `apptainer` / `docker` pull them on first use. The `--*_container` options still override an image. A GitHub Actions workflow (*containers*, run by hand) rebuilds the images whose environment changed and commits the addresses. CI reports an out-of-date image. `containers/build_singularity.sh` remains for building them yourself. The environments gain `procps-ng` (task metrics); the GADMA environment gains conda-forge's C compiler, so its image can build dadi without system packages.
- **nf-core modules for the plain steps:**
  - **fastp** is pinned to 0.23.4, the version the reads route was validated with (a recorded module patch). Historical paired-end units run as `FASTP_MERGE` (`--merge`, `--correction`), with the same minimum read lengths as before.
  - **samtools stats** of each duplicate-marked BAM (`variant_calling/qc/samtools_stats/`), which `BAM_QC` now reads instead of running it itself.
  - **bcftools stats** of the analysis VCF (`filtered_vcf/<name>.filtered.bcftools_stats.txt`).
  - **ADMIXTURE:** one run per K, in parallel (a recorded patch keeps each run's log for its CV error). Before it, `ADMIXTURE_PREP` (PLINK input, as before); after it, `ADMIXTURE_GATHER` (`structure/admixture/`, as before, plus `K*.log`).
  - MultiQC now also shows samtools stats and bcftools stats.
  - The museum-specific steps stay local: bwa-mem2 (merged-pair read groups), MarkDuplicates (both-end duplicates), damage masking, HaplotypeCaller (per-sample ploidy) and the packed joint genotyping.
- **`demorigin_setup.py` is slimmer.** It writes `params.yaml` (and `local.config` with the per-task ceilings when running on one machine), then prints the command to run: `nextflow run … -profile <software>[,clark | slurm_tiered | slurm] -params-file params.yaml -resume`, on SLURM as an `sbatch` head job, with one image cache shared by every run. It no longer writes `run_demorigin.sh`, `submit_slurm.sh`, `test_setup.sh`, `demorigin.config` or `build_containers.sh`, and asks no image paths. Rerun it with `--answers answers.json` to update a run folder.
- **New profile `slurm_tiered`:** the tiered SLURM settings for any cluster (`--slurm_queues`, `--slurm_hours`); it now also reads `--slurm_options` and `--slurm_queue_size`. `-profile clark` is the same with Clark's partitions.
- **Rerunning an older run folder** with this version reruns read trimming and everything after it (`-resume` cannot reuse them), because the trimming step changed module.
- **Test profiles:** `test` and `test_calling` now fit 2 GADMA repeats with no extra batches. Since 1.23 the defaults asked 3 repeats to agree and added batches up to 30 repeats, so the real (non-stub) test runs took hours and hit their 2 h task limit.
- **Software versions in real runs:** every step's `versions.yml` is tidied into one layout before the report, the workbook and MultiQC read it (process at column 0, tools under it), and heredoc end markers start at column 0. In real (non-stub) runs a script's indentation, or a helper's multi-line output, could make the file unreadable and stop the run at the end; stub runs never showed it.

Review before release:
- **Pilot projection:** the full-run wall-time estimate assumed one GADMA fit at a time since `--max_cpus` was retired. It now uses the machine's CPUs on one machine, and the per-job estimate on a cluster.
- **Messages:** the advice for text-typed options and for the retired `--max_*` options no longer points to the run scripts that 1.26 removed.
- **ADMIXTURE module:** its `meta.yml` describes the `log` output added by the local patch (nf-core module lint passes).
- **Docs:** `docs/parameters.md` lists every option, generated from the schema; the consistency check keeps it in step. Clearer descriptions for `--engine`, `--seed`, `--skip_gadma`, `--skip_origin` and `--cohort_name`. CITATIONS.md adds dadi, samtools/bcftools, ADMIXTURE, TreeMix, PLINK, msprime, minimap2 and MultiQC. The README names the analyses beyond the three lines of evidence.
- **CI:** a new `images` job (weekly and on demand) runs the real tests with the prebuilt Docker images: the calling route against the simulated truth, and the VCF route with structure and `--refine_populations auto`.
- **Docker runs:** tasks get a writable home and cache folders (`HOME=/tmp` under Docker; `MPLCONFIGDIR`, `XDG_CACHE_HOME` for every engine). Run as the user with `HOME=/`, every Python process rebuilt matplotlib's and fontconfig's caches; GADMA starts many processes.
- **Temporary files off the compute node's `/tmp`.** Every step sets `TMPDIR` to a short folder of its own under `$HOME/.demorigin_tmp` (in `beforeScript`, passed into Singularity and Apptainer), removed when the step ends (`afterScript`). On a cluster node whose `/tmp` filled up, GADMA stopped with `No space left on device`. The folder is not the work folder: Python's multiprocessing puts a socket there, and long work paths exceed the socket path limit (`AF_UNIX path too long`). If `$HOME` is not writable, `/tmp` is used as before; under Docker the container's own `/tmp` is used. Not part of the task hash, so `-resume` reuses finished steps. A cluster profile's own `beforeScript` takes precedence. For 1.25 runs, the same setting can be added with a `-c` config (see the 1.26.0 release notes).
- **GADMA resources from the cluster pilot.** A GADMA task asks for `--gadma_repeats` + 2 CPUs: one per repeat plus two for GADMA's main and manager processes, which took about two-thirds of a CPU from the repeats in a 10-repeat fit. Memory grows with the repeats and with time: 3.5 GB per repeat + 8 GB, at least 32 GB (was a fixed 32 GB). On the cluster, four 24-repeat fits passed 34 GB after 31–38 hours, with every process growing. Exit status 1 is now retried for GADMA: when the memory limit kills its manager process, GADMA exits 1, which stopped the run. `-profile clark` caps memory at 120 GB, so a retry still fits the 128 GB nodes. The CI refits ask for one CPU per bootstrap refit (`--ci_refit_bootstraps`, 20), so all run at once (was 16 on SLURM, 4 elsewhere). Neither is part of the task hash, and GADMA's checkpoint fingerprint leaves out the CPU count, so running fits keep their checkpoints.
- **`--gadma_max_repeats` scales with `--gadma_repeats`.** The default is now 0, meaning three batches (3 × `--gadma_repeats`: 30 with the default 10, as before, so default runs keep their task hashes). Raising `--gadma_repeats` to 24 now leaves room for further batches; before, a fixed cap of 30 silently allowed none. A cap below twice `--gadma_repeats` gets a warning.
- **GADMA checkpoints survive an interrupted save.** A save swaps two copies by renaming; a job killed between the renames (on the cluster, by the memory limit) left only the previous copy, and the next attempt deleted the checkpoint as incomplete and refit from scratch (a 24-repeat fit lost about 1.5 days). The previous copy is now restored and the fit resumes; the fingerprint is written before the swap; and a checkpoint that cannot be reused is moved to `<checkpoint>.discarded` instead of deleted, with the reason in the task's log.
- **New: `scripts/gadma_progress.py`.** How far running GADMA fits have got, from their work folders: batch, GADMA's clock, each repeat's stages, evaluations and best log-likelihood, and how many repeats agree by the pipeline's rule. For a fit resumed from its checkpoint it also gives the total time and the number of resumes (GADMA restarts its own clock and counts at each resume). Finds your GADMA jobs in the SLURM queue, or takes job IDs or work folders. `docs/usage.md` gains *Speeding up GADMA and checking a running fit*.
- **Refinement message:** with `--refine_populations auto` or a previous run, samples the QC removed no longer show up as "no row in the refinement".

Audit before release. The first two entries can change results.
- **The reported GADMA model could come from a repeat that had not converged.** With linked SNPs (the default) the pipeline reported GADMA's lowest-CLAIC model. CLAIC's penalty means nothing away from an optimum and can be thousands of units off, so that model could belong to a repeat far below the best likelihood, while the repeat agreement was judged on the best ones. The best CLAIC is now reported only if its repeat reached the best log-likelihood (the tolerance of the agreement check); otherwise the best log-likelihood is. `model_chosen_by` records the choice. Runs of 1.25 can get the same without refitting: add `--model_criterion logLL` and `-resume`.
- **Ranking when not every fit converged.** GADMA prints a CLAIC as `30930.55 (eps=1.0e-05)`, which was not read. With several model structures no criterion was left, and the first fit in the list was called the best. Such sets are now ranked by AIC from the log-likelihood and the parameter count, labelled as uncorrected for linkage. Sets with one structure are ranked by log-likelihood, as before.
- **Collection years in the temporal signal.** `TEMPORAL_SIGNAL` took the second column of `--sample_years` as the year whatever its header said; a table with other columns gave it no years. It now reads the table as every other step does. `sample,year` tables are not affected.
- **GADMA memory and speed.** GADMA sent every evaluation made so far to its shared results table at each improvement, and each repeat read all repeats' entries back. The launcher now stores one model per entry and reads one repeat's row. In a test with 24 repeats of 6,000 evaluations an improvement took 0.03 s instead of 12 s, and no extra memory instead of 0.4 GB. Fits, checkpoints and fingerprints are unchanged.
- **GADMA's own CLAIC is skipped.** With linked SNPs GADMA scored every repeat by CLAIC at the end of each structure stage, once more at the end, and again for each finished stage after every resume. For a 3-population model that is 500 or more simulations per step size, up to four step sizes, usually ending in `None`. A resumed test fit sat in it for over 16 minutes and now finishes in under 3. The score was also wrong: GADMA 2.0.3 ignores the bootstrap spectra in it. The CLAIC in the report comes from `GADMA_CI` and is not affected.
- **A resumed GADMA repeat keeps its best value.** A best model found before the last structure stage was missing from the results table after a resume from a checkpoint.
- **No idle time after a GADMA batch.** The checkpoint timer kept a finished task open until its next save was due, up to `--gadma_checkpoint_minutes` (15) with all its CPUs.
- **Merged repeat batches** take each criterion's best model from the batch that wins on that criterion, and keep GADMA's note about parameters at their bounds. A GADMA log without a results table no longer starts batch after batch.
- **`scripts/gadma_progress.py`** reads the best values from GADMA's results table. It read the genetic algorithm's log, which misses the final local optimisation, and showed repeats finished before a resume as having no result.
- **Populations the QC empties** are left out of the population models with a warning; the SFS step used to stop. Wrong names in `--pop_sets` still stop the run at the start.
- **`--pilot`** fits the most demanding model the full run would fit, not always `1,2,2`. Its advice uses the run's own stopping rule (`--gadma_stuck_generations`) and `--min_repeats_agree`.
- **Setup scripts:** `demorigin_setup.py` asks for generation time and callable length also when no mutation rate is given (the pipeline has a default). `make_samplesheet.py` prints its warnings about missing coordinates.
- **New: the tree check (`TREE_CHECK`, `bin/tree_check.py`).** Which of the three rooted trees a set of three populations supports is read from its joint spectrum before any fit: the pair that differs least per SNP and the pair that shares most derived alleles, each with block-bootstrap support, plus Fst and an f4 test for gene flow. On the cluster, two fits of one set ran for days on trees the data did not support; in the one looked at closely, all 24 repeats had migration at its upper limit between the two populations the tree kept apart, and one repeat in 24 reached the best likelihood. Reported in `tree_check/`, the HTML report (which says whether GADMA's best tree agrees) and the workbook's `Tree_check` sheet. Pairwise difference alone is fooled by heavy DNA damage in one population, so a tree is clear only when both statistics agree in `--tree_min_support` (0.95) of the bootstraps.
- **New: `--topologies supported`** fits only the tree the check supports (a third of the jobs), and all three where it is not clear. The default stays `all`. The fits are the same ones `all` makes, so switching with `-resume` repeats nothing.
- **Renaming a fit no longer loses its progress.** Checkpoints and finished fits are filed by set, order and model, so writing a set in another order started its fits from scratch. A fit with nothing under its own name now takes over a folder beside it that holds the same inputs. This also recovers a checkpoint from `<name>.discarded` when its inputs come back.
- **Docs:** `docs/usage.md` has a section on choosing the tree: what the population order means, when to fit one tree and what that gives up, and wording for a methods section.
- **Clean-up:** one popmap parser in the workflow, shared readers in `temporal_signal.py`, one rule for "the repeats agree".

A second demographic method, and checks that need no model. GADMA stays the default, and its results do not change.
- **New: `--demography gadma | diyabc | gadma,diyabc | none`** chooses the demographic method. `--skip_gadma` still works and is the same as leaving `gadma` out.
- **New: DIYABC Random Forest (`--demography diyabc`).** It simulates data under candidate histories of two or three regions and lets a random forest decide which ones the data resemble: in which order the regions branched off, and after one arrival or several (below). Give `--diyabc_source` and two or three `--diyabc_regions` (`--diyabc_second_arrival` for a region that may have been colonised twice), or your own histories with `--diyabc_scenarios`. It repeats itself without old specimens, damage-type SNPs and mixed specimens, checks that the simulations can reproduce the data, and calls a claim well supported, favoured or not settled, and others ruled out. About half an hour per run on 8 CPUs.
- **New: the haplotype checks (`HAPLOTYPE_CHECKS`), on by default.** Long identical stretches of genome within and between specimens show which populations crashed recently, whether one crash is older than another, whether several regions share one crash, and which specimens look mixed or inbred. No demographic model is used. Ages are relative; `--recombination_rate` gives generations. `--skip_haplotype_checks` turns them off.
- **Report, workbook and methods text** have a section for each: plain findings with their limits in the summary, a figure, tables (`DIYABC_*` and `Haplotype_*` sheets) and methods paragraphs for the run's own settings. The report leaves out the GADMA table when GADMA did not run.
- **New environment and image `diyabc`** (abcranger and compilers), only needed for `--demography diyabc`. DIYABC's simulator has no conda package: the pipeline compiles it once from its source at a fixed commit, downloaded by the machine Nextflow runs on. `--diyabc_simulator` uses your own copy.

Any species, any populations. The first two entries change results for runs that relied on the old defaults.
- **Breaking: no built-in mutation rate.** Without `--mutation_rate`, GADMA used 2.0e-8 per site per generation, a mushroom's rate, for any organism. Now its split times are then relative (comparable between population sets, but not generations or years), with a warning, and nothing is dated. `--mutation_rate_default` and `--mutation_rate_default_range` are gone; a run that still passes them stops with the remedy. **To keep the old dates, give the old values:** `--mutation_rate` 2.0e-8 and `--mutation_rate_range` '3.6e-9,4.1e-8'. `docs/usage.md` has a new section on choosing a rate, with published ones for several groups.
- **The haplotype checks find out what a long stretch is.** They used fixed lengths (10–100 kb), which fit a species with a SNP every 50 bp and mean nothing in a mammal's genome. The length is now read from the data: the shortest from 20 kb up that is rare in the most diverse population. Diverse species keep 20 kb and get the same results as before, except that very recent crashes are now dated from longer stretches. `--haplotype_length` sets it. The report says when contigs are too short, or when even the most diverse population is mostly identical stretches.
- **Coordinates are optional.** Only the search for the geographic origin needs them. Without any, `--skip_origin` runs everything else; the report then has no maps. A population missing from `--pop_coords` was left out of the search without a word, and now gets a warning.
- **Population names are checked before anything runs:** letters, digits and `_`, starting with a letter. The files that hold GADMA's models take no others, so with names such as `North-Sea`, `St.Kilda` or `1` the fits ran for days and then had no model to report. Such a name now stops the run at once, with a suggestion; `make_samplesheet.py` changes it for you. So do a sample listed with two populations and an `--outgroup_pop` that no sample has.
- **Names that look like something else work:** a population called `No` or `on` stopped GADMA, which read it as false or true, and a samplesheet turned a sample called `12E4` into `1.2E+5` and refused one called `1234`. `ploidy` accepts `1` and `2`, as documented. A header line in the popmap is skipped.
- **Haploid organisms called as diploid** (`--ploidy haploid`) counted twice in DIYABC, and the haplotype checks flagged every specimen as mixed, because its whole genome looked like one identical stretch. Both now count one genome copy.
- **Report and methods text:** the methods paragraph names the bcftools version that filtered the variants (it could name another step's) and only the analyses that ran; introductions that no model dated are no longer listed among the answers; the report's header names only what ran.
- **`--projections` with different values went to the wrong populations.** With all three trees fitted, the populations change order but the numbers did not, so each tree was fitted to a different spectrum and their likelihoods could not be compared. The numbers now stay with their populations. Equal values and the automatic default were not affected. A wrong count stops the run at the start.
- **ADMIXTURE no longer assumes a human karyotype.** PLINK reads chromosome numbers as human ones: chromosome 24 was dropped as a Y, and one numbered 27 or more stopped the run. Contigs now get neutral names before that step.
- **Reference sequences over 536 Mb** stop the reads route at the start; GATK cannot index them and failed after the mapping.
- **Polyploid genotypes stop the run** with a clear message; they were read partly.
- **The results folder no longer fills with intermediate files.** The reads route copied the reference index, every mapped BAM and every damage-masked BAM into the results (`bwamem2_mem/`, `damage_mask/`, `prepare_reference/`, `bam_readgroups/`, `gvcf_prepare/`), whatever `--save_alignments` said. They now stay in the work folder. In older results these folders can be deleted, unless you want to keep the BAMs.
- **`-profile slurm_tiered` asks for your partitions** (`--slurm_queues`, `--slurm_hours`). They defaulted to Clark University's; `-profile clark` still sets those.
- **Setup script:** asks for Nextflow 25.10.4 or later, as the pipeline does (it accepted 24.4). Coordinates can be left out. It explains that there is no default mutation rate.
- **Docs:** README, usage, methods and output pages checked against the code. The options most runs need are grouped by topic; the results folders and workbook sheets are complete; examples use neutral names; notes about old versions are in this file only.
- **Tests:** real and stub runs with awkward names, without an outgroup, coordinates, years or rates, and with haploid samples only. New checks compare the documentation with the code (options, results folders, workbook sheets) and keep names of single studies out of both.

**Commands missing from some images**

Found on a cluster run and by a new test that looks in every image for the tools its steps call.

- **The call-rate filter per population was skipped in containers.** `--min_pop_call_rate` (each population needs half of its samples called at a site) and the handling of single haploid samples used `join`, which the bcftools image does not have, and carried on without a message. This affects every earlier version run with Docker, Singularity or Apptainer; conda runs were right. To see whether a finished run had the filter: `grep expression results/filtered_vcf/*filter_log.tsv` says `none` if it was skipped. Such a run needs its filters and everything after them repeated (`-resume` keeps the calling). If no sample can be matched to a population, the step now stops.
- **GADMA under Singularity kept no checkpoints**, because its image has no `find`. Only 1.26.0 before its release; images built with earlier versions were not checked.
- **DIYABC's simulator did not compile under Singularity** (no `tar`), and gzipped reads could not be mapped (no `gzip`).
- **Temporary files under Singularity** went to the compute node's `/tmp` after all: the folder set up for them was not mounted into the container.
- **Tests:** `tests/image_tools.py` and a workflow that runs DIYABC, the reads route and the route from per-sample calls with the real Singularity images.

**Mixed samples and failed origin searches**

- **A mixed sample no longer costs the samples it resembles.** DNA of two individuals looks related to both, and its false heterozygotes make it look related to others too. With `--remove_relatives`, good samples were removed as its "relatives", and `--exclude_mixed` then removed the mixed one as well. The mixture check now comes first: with `--exclude_mixed` the sample leaves before clones and relatives are looked for, and without it its likeness to others is not counted as relatedness. Runs with both options can keep more samples than before.
- **The mixture check leaves out samples that the missingness filter removes**, as before, though it now runs ahead of that filter.
- **An origin search that found no location is no longer among the report's answers.** A best point on the edge of the search grid, or a diversity cline that does no better than chance, was given as "places the origin at …" with a nearest population, and its warning stood elsewhere. It is now a caveat that says what the point is, `origin_estimates.tsv` has `none (not a location)` as its nearest population, and the maps do not mark it. The order of the populations by ψ stays an answer.

**DIYABC: unsampled populations, and the origin**

- **The built-in histories no longer assume that one sampled population founded the next.** Before, every history was a chain of direct foundings, so a region could be called first, with many votes, when the data only showed that its line had branched off first. In simulations, a strong vote for one region was wrong in every case in which one region had founded both of the others. The claims are now *X branched off first*, *all at about the same time* and *more than one arrival* (with two regions: one arrival or more), and each groups direct foundings with histories that pass through places nobody sampled. On simulated data, winners with 80% of the votes or more were right in 99% of cases, and on 28 data sets from another simulator, full of unsampled places, the right region won every time ([methods](docs/methods.md#order-of-branching-arrivals-and-origin-diyabc-random-forest)).
- **Results made with the earlier histories:** read "X first" as "X branched off first", and ignore what was ruled out. This affects development versions only.
- **New: `--diyabc_test_origin`** compares an origin near the source, near the regions and elsewhere, with its own simulations, report section and workbook sheets. It is the weaker test: a favoured origin was right in about 8 of 10 simulated cases, so the report never calls one well supported.
- **`--diyabc_second_arrival`** now adds such a history to every claim.
