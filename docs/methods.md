# demorigin: Methods

How each analysis works, what it assumes and how to read its result. How to run the pipeline is in [usage.md](usage.md); the output folders and files, in [output.md](output.md).

## Contents

- [Why three lines of evidence](#why-three-lines-of-evidence)
- [Model choice, convergence and units](#model-choice-convergence-and-units)
- [Does the best model fit? Residuals](#does-the-best-model-fit-residuals)
- [Do the population sets agree? Cross-trio consistency](#do-the-population-sets-agree-cross-trio-consistency)
- [Dating the splits: mutation-rate and generation-time uncertainty](#dating-the-splits-mutation-rate-and-generation-time-uncertainty)
- [Genotype QC: mixed samples, reference bias, diversity per bp](#genotype-qc-mixed-samples-reference-bias-diversity-per-bp)
- [Model comparison: bottlenecks, migration, robustness of the topology](#model-comparison-bottlenecks-migration-robustness-of-the-topology)
- [Old museum specimens](#old-museum-specimens)
- [Parameter uncertainty](#parameter-uncertainty)
- [Separate introductions: how many lineages does each region hold?](#separate-introductions-how-many-lineages-does-each-region-hold)
- [Population structure](#population-structure)
- [Order of branching, arrivals and origin: DIYABC Random Forest](#order-of-branching-arrivals-and-origin-diyabc-random-forest)
- [Haplotype checks: crashes and founding events](#haplotype-checks-crashes-and-founding-events)
- [Caveats worth taking seriously](#caveats-worth-taking-seriously)
- [Validation](#validation)

## Why three lines of evidence

GADMA infers a population tree, sizes, split times and migration rates — but it never places ancestors in space. So "site of origin" is answered by combining:

| Evidence | What it gives | Requirement |
|---|---|---|
| **GADMA topology comparison** | Which population is the first-diverging (ancestral) lineage; timing and direction of splits and gene flow | ≤ 3 populations per set |
| **ψ directionality index + TDOA** (Peter & Slatkin 2013) | A point estimate of the expansion origin with bootstrap CI, and an ordering of populations by distance from it | Polarised alleles (outgroup or INFO/AA), ≥ 3 populations with coordinates |
| **Diversity cline** (serial founder effect) | Location from which heterozygosity declines most steeply | ≥ 3 populations with coordinates |

**How topologies are tested.** GADMA labels populations "most ancient first", and the most recently formed population joins the next split, so label order *is* the topology. For each set of 3 populations the pipeline runs GADMA once per distinct rooted topology (3 runs; swapping labels 2 and 3 gives an equivalent model) and recomputes the log-likelihood of each best model from its demes graph against the same SFS with moments. All runs in a set have the same number of parameters, so ΔlogL is directly comparable (= ΔAIC/2).

**The tree check before the fits (`TREE_CHECK`).** The same question is answered without a model from the joint spectrum of each set of 3 populations and its block-bootstrap spectra (`bin/tree_check.py`):

- **Difference:** the mean pairwise difference between two populations per SNP (d<sub>XY</sub>; Nei & Li 1979). The closest pair has the smallest. Drift within a population after its split leaves it unchanged, so a bottleneck does not mislead it, and it does not depend on the ancestral allele. Errors do matter: false variants in one population raise its difference from both others.
- **Shared derived alleles:** the mean product of the two populations' derived-allele frequencies, which is outgroup f3 with the ancestral allele as the outgroup (Patterson et al. 2012). The closest pair has the largest. Errors private to one population barely change it, but it needs polarised alleles.
- **Clear** only when both give the same pair in at least `--tree_min_support` (0.95) of the bootstrap spectra; otherwise `--topologies supported` fits all three trees.
- **Gene flow:** in a tree without it, the population that splits off first shares equally much with the other two. The check reports that difference, f4(ancestral, first; second, third), with a bootstrap z; |z| > 3 is noted in the report.
- **F<sub>ST</sub>** of each pair is Hudson's estimator (Hudson et al. 1992) as a ratio of averages (Bhatia et al. 2013). It is shown for information and never decides the tree, because a bottleneck raises it: in the bundled simulation, with the history (P0,(P2,P4)), the lowest F<sub>ST</sub> is between P0 and P2, while both statistics above give the right tree in every bootstrap.
- **Limits:** strong gene flow between two populations that are not closest relatives can make them the closest pair by both statistics. No check on three populations can rule that out.

Tested on spectra simulated with msprime (8 chromosomes per population, 200 blocks of 50 kb, 9% of ancestral alleles mislabelled): the right tree was clear with gene flow between the closest pair, with weaker gene flow outside it, and with a severe bottleneck in the first population to split; a star-shaped split came out as unclear; and heavy damage in one population, which made the difference alone support a wrong tree in every bootstrap, came out as a conflict, so all trees would be fitted.

The report then checks agreement: is the population nearest the ψ origin also GADMA's ancestral lineage?

## Model choice, convergence and units

- **CLAIC is used only for converged fits.** Its penalty term, tr(J H⁻¹), is meaningful only at a likelihood optimum. If any fit in a comparison has not converged, the ranking falls back and says so: GADMA's AIC when the SNPs were treated as unlinked, otherwise the log-likelihood (fits of one structure) or AIC from the log-likelihood and the parameter count (several structures), both uncorrected for linkage. GADMA's own CLAIC is never used (see below).
- **Which repeat's model is reported.** With linked SNPs, the repeat with the best log-likelihood. GADMA 2.0.3 can also score its repeats by CLAIC, but it takes the gradient on the data instead of on each bootstrap spectrum, so its score does not use the bootstraps at all; the launcher (`bin/gadma_patched.py`) skips it, which also saves hours per fit. With unlinked SNPs (`--thin_all`), `--model_criterion aic` reports GADMA's best AIC. `model_chosen_by` in `topology_ranking.tsv` and the `GADMA_runs` sheet gives the choice for every fit.
- **Bootstrap replicates:** use at least 3× the model's parameter count. That is about 200 for a three-population 1,2,2 model with migration. The report warns when there are too few.
- **Topology ranking** uses CLAIC = −2 logL + 2 tr(J H⁻¹), computed from the bootstrap spectra. This is the composite-likelihood AIC, valid for linked SNPs. ΔCLAIC > 10 is strong support, 4–10 moderate, and below 4 the topologies are not distinguishable. Without bootstraps the report falls back to raw ΔlogL and labels it as uncorrected for linkage.
- **Convergence** is checked three ways:
  - how many independent GADMA repeats reached the best likelihood;
  - whether those repeats also **agree on the values the report uses** (pairwise divergence times, present-day sizes, founding fractions). Repeats at the same likelihood whose values differ by more than 25% sit on a likelihood ridge: the data constrain a combination of the values, not each one, so report the range. Table `repeat_parameters.tsv`, sheet `Repeat_parameters`;
  - whether the best parameters are a true optimum (zero gradient, positive-definite Hessian). Non-converged fits are flagged and never get Godambe CIs from a point that is not an optimum (see *Parameter uncertainty* for the fallback).
- **Nothing is interpreted until the repeats agree.** A population set's topology, model tests, founder sizes, split times and dates enter the summary only when its best fit is reproduced and at an optimum:
  - at least `--min_repeats_agree` (3) independent GADMA repeats reach the best log-likelihood (within max(1, 0.1% of |logL|));
  - every alternative fit it is compared with is reproduced the same way (an alternative stuck below its optimum makes the difference look larger than it is);
  - the Godambe check finds an optimum, or the CI refit's re-optimisation reaches one.

  Otherwise the summary has one **NOT INTERPRETED** line for the set, giving the reasons. The tables keep the raw fit output, marked: `topology_ranking.tsv` (`status`, `repeats_agree`), `model_tests.tsv` (`support_for_best`: unresolved), `split_timeline.tsv` and `lineage_dates.tsv` (`interpreted`). The cross-set checks use the converged sets only. Defaults are sized for this: `--gadma_repeats 10`, `--gadma_stuck_generations 200` (GADMA's own default is 100) and `--ci_refit_maxiter 200`. They cost CPU time: a GADMA job uses 12 CPUs (one per repeat and two for GADMA itself), and the refits take hours per set.
- **Extra repeats until they agree.** When fewer than `--min_repeats_agree` repeats reach the best log-likelihood, the GADMA step runs another batch of `--gadma_repeats` repeats with the same settings and fresh random starts, and merges it in. It stops once enough agree or at `--gadma_max_repeats` (default 0: three batches, 3 × `--gadma_repeats`; set it to `--gadma_repeats` to turn this off). Each batch has its own checkpoint, so a killed task resumes the batch it was in; finished batches are reused (with `--gadma_keep_finished false` they are fitted again). The merged folder looks like one GADMA run (numbered repeats, result tables listing all of them, the best model overall); `batches.tsv` lists the batches and each batch's log is kept as `GADMA_batch<k>.log`. Batches run one after another in one task, so allow for up to `--gadma_max_repeats / --gadma_repeats` times the time of one run.
- **CLAIC in the ranking table** is shown only where it is valid (a converged fit with a positive Godambe penalty; `claic_valid`, `claic_penalty`). `n_parameters` counts the model's parameters; `n_parameters_estimable` leaves out those at a constraint, which the Godambe step cannot estimate. Fits of one structure (say 2,1,1) differ in parameter count because GADMA chooses each epoch's size dynamics (constant: one size; linear or exponential: two) and a migration rate estimated as 0 drops out of the exported model; `model_shape` lists both for every fit.
- **Founder tests.** A founding size alone is a parameter value. With `--founder_tests` (default, in the CI refit step) every population whose size changes after it splits off is tested: the best model is refitted with that population at one size since the split (every other parameter free), and the two fits are compared by a likelihood-ratio test adjusted for linked SNPs (Coffman et al. 2016; `moments.Godambe.LRT_adjust` on the block-bootstrap spectra; chi-square, 1 df). The result fills `support_for_best` of the founder rows in `model_tests.tsv` (`lrt_p`, `lrt_D_adjusted`) and the founder lines of the summary. `present_vs_source` (founding size × growth) is identified even where the founding size and growth trade off along a ridge, and `at_bound` flags founding sizes at GADMA's size bounds (0.01 or 100 × the source).
- **Units, and comparing times across population sets.** Each population set's SFS keeps a different share of the genome: its projection drops sites with too few calls in *its* populations, and polarisation drops sites without an outgroup call. `BUILD_SFS` records that share as `site_fraction`, and GADMA is given an effective length of L × `site_fraction` for that fit. All sets then share one time scale:
  - **absolute**: `--mutation_rate` + `--callable_length`, the genome-wide callable bp (variant and invariant) passing the same site filters as the VCF. Times are in generations, sizes in individuals.
  - **relative** (no `--mutation_rate`): μ × L is fixed at 1. Times are not absolute, but a split at 2,000 in one set is older than a split at 1,000 in another. Multiply by 1 / (μ × L_callable) once you have estimates.
  - **fixed** (legacy): `--mutation_rate` + `--sequence_length` gives every set the same L, so times are **not** comparable across sets. The report says so.

  The report has a **divergence-time table** with one row per population pair per set, using CIs where available. Pairs fitted in more than one set (for example PopA–PopB in the sets A,B,C and A,B,D) are checked for CI overlap.

## Does the best model fit? Residuals

For every best model the summary compares the observed SFS with the model SFS, after optimal scaling:
- `*.marginal_fit.png`: observed vs. expected allele-frequency spectrum, one panel per population. This shows where in the frequency range the model misses.
- `*.residuals.png`: moments' joint-SFS comparison (data, model, Anscombe residual maps and histograms).
- The report's **Goodness of fit** table gives the fraction of SFS cells with |residual| > 3. Up to 1% is *good*; above 5% is *poor*, meaning every candidate is wrong somewhere. Linked SNPs inflate residuals a little.
- **Where the model misses** (`goodness_of_fit.tsv`): the residuals are summarised by region of the spectrum — singletons, private variants, shared low-frequency, shared intermediate, and high-frequency derived alleles — as the share of cells off by more than 3 and the mean residual (> 0: more SNPs observed than expected). `misfit_pattern` names the worst region and its usual cause: rare variants point to genotyping error, damage or a recent size change; private variants to drift in one population; shared variants to hidden structure, pooled lineages or gene flow; an excess of high-frequency derived alleles to misassigned ancestral alleles.
- **Polarization check** (unfolded fits): with a fitted `p_misid`, it reports that value (`p_misid_fitted`) and whether a further share would still improve the fit. Without one, the share of misassigned ancestral alleles, p, is estimated with the demography held at its fit, (1 − p) × model + p × mirrored model, and the misfit is recomputed folded, which removes polarization altogether. `p_misid_post_hoc`, `misid_loglik_gain`, `fraction_gt3_folded`, `fraction_gt3_with_misid` and `polarization_signal` (strong when folding removes most of the misfit or a sizeable p improves the fit clearly).
- An excess of singletons is flagged per population, because it points to genotyping error, DNA damage or an unmodelled recent expansion.

Ranking only says which model is least bad; read this table before interpreting parameters.

## Do the population sets agree? Cross-trio consistency

Each set's best rooted topology is broken into rooted triplets (A,B|C: A and B share an ancestor C does not). The triplets from all sets are combined with the BUILD algorithm (Aho et al. 1981):
- **Compatible:** the report gives the combined rooted tree. It also checks that divergence times from different sets follow its nesting: a pair inside a smaller clade must split more recently. Pairs out of order are listed, and flagged as inconsistent when their CIs exclude the expected order.
- **Conflicting:** the report names the triplets that clash, both direct contradictions and those whose removal alone restores compatibility. It then repeats the check with well-supported topologies only (Δ ≥ 4 to the best alternative topology). A conflict that disappears there is noise from weak fits. A conflict that remains points to gene flow, admixed or pooled populations; compare with the f-statistics and TreeMix.

Output: `report/trio_consistency.tsv`, `trio_time_order.tsv`, and the `Trio_consistency` / `Trio_time_order` sheets.

## Dating the splits: mutation-rate and generation-time uncertainty

Split times in absolute units come from one mutation rate (and one generation time for years), but the rates are rarely known within a factor of two, and that uncertainty usually dominates. Each split of the best model of each set is dated by Monte Carlo (20,000 draws):
- the split time is drawn from its fitted 95% CI (log-normal; the point estimate if there is no CI);
- the mutation rate and generation time are drawn log-uniformly over their ranges.

```
--mutation_rate 0.00000001 --mutation_rate_range '0.000000005,0.00000002' \
--generation_time 1 --generation_time_range '0.5,2' --dating_threshold_year 1800   # optional
```

- **Reported:** the central 95% of the dates in years before sampling and in calendar years, their median, and, with `--dating_threshold_year` (e.g. a known introduction or settlement date), **P(after threshold)**. The verdict then says after (P ≥ 0.95), before (P ≤ 0.05), or "the data do not decide". Without a threshold year the dates are reported without a comparison.
- **Sampling year:** dates count back from `--sampling_year`, or by default from the **median collection year** of the analysed specimens (from `--sample_years` or the samplesheet), otherwise from the run's year.
- **Fit quality is stated with every date.** A date gets a ⚠ and a plain WARNING when:
  - the best model is not at a likelihood optimum;
  - its CI came from bootstrap refits that did not converge;
  - it has no CI;
  - the GADMA repeats did not reproduce the optimum.

  A confident-looking date from a weak fit is the easiest result to over-read.
- **Outputs:** `split_timeline.tsv` gains `fit_issues`, `generations_low/high`, `years_low/median/high`, `calendar_from/to`, `p_after_threshold` and `vs_threshold`.

### Which rate dates the splits

**No `--mutation_rate`?** Then nothing is dated. GADMA fits in relative units and the splits can only be compared with each other. The pipeline has no built-in rate, because rates differ about a hundredfold between organisms; [usage.md](usage.md#which-mutation-rate) lists published ones. The rate given sets only the time scale of the fit, so changing it later changes the dates, not the tree or the relative sizes.

**Temporal signal (`TEMPORAL_SIGNAL`, with `--sample_years` and an outgroup).** If the specimens span enough years, the later ones carry more derived alleles, and the slope of that increase on collection year is a substitution rate per site per year. This is root-to-tip regression, as in TempEst (Rambaut et al. 2016).
- **What is measured.** For each specimen, the share of derived alleles at polarised **transversion** SNPs it is called at; post-mortem damage would add false C→T/G→A derived alleles to old specimens. The rate is the slope × polarised SNPs ÷ (callable bp × share of sites with the ancestral state known). Only SNPs that pass the rules defining the callable length are counted (`--min_pop_call_rate` in every ingroup population, `--max_missing`), so the numerator and denominator describe the same sites.
- **Tests.** A 95% block-bootstrap interval for the slope (`--temporal_block_bp`, 1 Mb). Date randomisation over all specimens, and within populations (the refined ones with `--refine_populations`), so a population difference that lines up with collection years cannot pose as a clock. At least `--temporal_min_span` (20) years are needed.
- **A clock** when the slope is positive, its interval excludes 0, and both randomisations give p < 0.05. Otherwise the upper end of the interval still bounds the rate. The step says whether that bound rules out the fast end (and, with a clock, the slow end) of mutation rate ÷ generation time.
- **`--dating_rate`:**
  - `auto` (default): with a clock, splits are dated with the rate per year (years = t × μ_GADMA / rate; no generation time needed). Without one, rates of μ/g above the upper bound are removed from the draws, and the report says what share was removed.
  - `temporal`: dates only with a clock; otherwise splits stay in generations.
  - `given`: the rate ranges alone.
- **What to expect.** A century of collections at ~10⁻⁸ per site per generation adds tens to a few hundred mutations per genome. So expect an upper bound rather than a clock unless the rate is at the fast end or the specimens span longer.
- **Read depth.** Old specimens are usually thinner, and thin calls can lose or gain derived alleles. The step regresses derived share on collection year *and* log mean depth, with block-bootstrap intervals for both, and reports whether depth affects the derived share. If the slope on year disappears once depth is allowed for, there is no clock. `--temporal_old_min_depth` also leaves out genotypes of specimens collected before `--old_sample_year` below that depth (FORMAT/DP, else summed AD), to test whether a slope survives on well-covered calls. `temporal_signal_samples.tsv` lists each specimen's mean depth and masked genotypes.
- **Caveats.** Site filters that drop SNPs but no invariant sites lower the rate; with `--scale_length_by_site_filters` the step corrects for them as GADMA does. A negative slope (old specimens more derived) is flagged as an artefact. A clock in derived-allele share assumes that the specimens descend from one population. Strong structure that lines up with collection years is what the within-population randomisation is for.
- **Outputs.** `temporal_signal/temporal_signal.json` and `temporal_signal_samples.tsv` (derived share per specimen); `report/temporal_signal.tsv`, the sheet `Temporal_signal`, and `dating_rate` in `split_timeline.tsv`.

### Museum specimens and the dates (`MUSEUM_BIAS`)

GADMA, like every spectrum method that runs on moments or dadi, treats all samples as collected at one time. Specimens collected decades before the modern ones carry less of the drift, mutation and splitting that happened since. With specimens spanning a century and an introduction a few hundred years old, the fitted split can move by a sizeable fraction, enough to change which side of a threshold year it falls on.

For the best model of each set, `MUSEUM_BIAS` runs a **parametric bootstrap with your sampling design**:
1. **Simulate.** msprime simulates `--museum_bias_reps` (20) spectra under the fitted model. Each analysed sample is placed at its own collection time: (latest collection year − year) / generation time, in generations. Projection and folding match the data.
2. **Refit.** Each spectrum is refitted as the pipeline fits your data: every sample treated as contemporary, the model re-optimised from the fitted values, and the scale set from the simulated segregating sites.
3. **Control.** The same is repeated with every sample at time 0. This separates the effect of collection times from the refit's own small-sample and optimiser bias.
4. **Measure.** The **museum bias** of a split is median(refit / truth) ÷ median(control / truth). Above 1 the split looks older than it is; below 1 it looks younger.

The report then divides each split time by a random draw from the replicate biases. It gives **corrected dates and a corrected P(after threshold)** next to the uncorrected ones, counting back from the latest collection year.

It also flags specimens collected before their population exists in the fitted model, a direct conflict between the model's split time and the collection dates.

Tested on a known two-population model: an introduction 600 generations ago, founded by 500 individuals growing to 10,000, with half the samples of each population museum specimens.
- At 1 year per generation (specimens up to 116 generations old) the bias was 1.03, within noise.
- At 0.25 years per generation (specimens up to ~460 generations old, close to the split) the bias was 0.72: the uncorrected fit puts the split 28% too recent.

**When it runs.** The bias step needs:
- absolute units (`--mutation_rate` with a callable length);
- collection years;
- `--generation_time` or `--generation_time_range` (the geometric middle of the range is used).

**Run time.** Each refit costs about `--museum_bias_maxiter` (30) × (refitted parameters + 1) model evaluations, and there are 2 × `--museum_bias_reps` refits, spread over the task's CPUs.
- **Times only (default, `--museum_bias_refit times`).** By default only the split and epoch times are refitted; sizes and migration stay at the fitted values, and the overall scale still comes from the segregating sites. The bias is a ratio of split times, and a three-population model has 2–4 times against 10–14 parameters in all. On a real test model this cut four refits from over an hour (never finishing) to under four minutes.
- **Order kept.** The times are refitted as positive increments over the next-younger time, so the graph stays valid. Before, a time was refitted only if a ±2% nudge kept the graph valid. When GADMA put two splits at nearly the same time, that nudge failed, both times were left fixed, and any bias came from the scale factor alone.
- **Time limit.** Model evaluations stop after 4× the time at the fitted model, and such points count as failed.
- `--museum_bias_refit all` refits every parameter.

GADMA reports a model in years when given a generation time; the step converts it to generations, since msprime and the mutation rate work per generation. Linear size changes (which msprime cannot simulate) are approximated by 20 constant steps for the simulation only.

Missing data, damage and genotyping error are not simulated. The recombination rate (`--museum_bias_recombination_rate`, 1e-8) only affects the spread between replicates. Turn it off with `--skip_museum_bias`. Outputs: `*.museum_bias.json/.tsv`, the `Museum_bias` sheet, and the `*_corrected` columns of `split_timeline.tsv`. A simpler sensitivity check is a second run with `--exclude_before 1950`, which leaves the old specimens out entirely.

## Genotype QC: mixed samples, reference bias, diversity per bp

`GENOTYPE_QC` reads the allele depths (FORMAT/AD) of the site-filtered VCF, for the samples kept by the sample QC.

- **Mixed or contaminated samples.** At a true heterozygote of a single individual the reads split roughly 50:50 (binomial). A specimen that holds several organisms, or DNA carried over from another specimen, adds calls where the second genotype contributes a minority of reads. The pipeline counts each sample's hets whose minor allele has < 30% of the reads (hets with ≥ `--ab_min_depth` 10 reads) and subtracts the binomial expectation at the same depths. The excess is measured **per callable bp**, because genotyping errors occur at a roughly constant rate per bp. The *share* of lopsided hets also rises when a sample simply has few true hets, so a share-based test would flag clean samples from bottlenecked populations; in the test data it flagged one. A sample is flagged when its excess per bp is a robust outlier in the cohort (> median + 4 scaled MADs) and its lopsided share is at least `--ab_max_excess` (0.05) above expectation. Such a sample is not caught by missingness or clone checks, but it adds false heterozygotes and false shared alleles, which push it toward the populations it is mixed with. Leave flagged samples out of `--popmap` unless the mixture is understood.
- **Reference bias.** Reads carrying non-reference alleles map worse, more so for divergent lineages and short historical reads. The populations furthest from the reference genome then look less diverse, which can pull the diversity cline and ψ toward the reference's own population. The check correlates, across modern ingroup samples, each sample's divergence from the reference (alt alleles per callable bp) with:
  - its reference-allele share at heterozygotes (0.5 without bias);
  - its missingness;
  - its mapping rate.

  It uses Spearman ρ with permutation p-values, and leaves old specimens out because they differ for other reasons. A trend of |ρ| ≥ 0.5 at p ≤ 0.01 is reported. If an origin estimate's nearest population is also the population closest to the reference, the report says the agreement may be partly artefactual.
- **Diversity per callable bp.** Per-population π summed over SNPs and divided by the population's callable bp (with `--input`). Unlike per-SNP heterozygosity, this counts invariant sites, so it is comparable between populations with different coverage. The report flags when it orders populations differently from the cline's per-SNP measure.

**Acting on it.**
- **`--exclude_mixed`:** the mixture check runs first, before the sample QC looks for clones and relatives (`MIXTURE_QC`, on per-sample callable bp from the GVCFs). With this option, flagged samples are left out of every analysis of the same run: SFS, ψ, cline and GADMA. The report lists them. Default: report only. Either way a flagged sample is not counted as anyone's relative: it holds DNA of two individuals and false heterozygotes, so it looks related to both of them, and even to others. Samples that `--max_sample_missing` removes are neither flagged nor part of the cohort the others are compared with. The later genotype QC reuses these flags instead of repeating the test: its cohort statistics would change once flagged samples are gone and could flag others that stayed in.
- **Cline statistic:** with `--input`, the **diversity cline is fitted on π per callable bp** whenever every cline population has it, otherwise on per-SNP heterozygosity. The report and figure say which was used.
- **How well the cline places the origin.** With 3–5 populations, some grid point usually gives a strong r, so r alone overstates the evidence. The cline therefore reports three checks (`diversity_summary.json`, `origin_uncertainty`):
  - a **permutation test**: diversity values shuffled among the populations, all orderings up to 6 populations, otherwise 999. p is the share of orderings at least as strong as observed; with 5 populations the smallest possible p is 1/120;
  - a **block bootstrap** over genomic blocks (`--psi_block_bp`): how far the origin moves, and how often it stays nearest the same population;
  - **leave-one-population-out**: how far the origin moves when each population is dropped.

  The report does not count the cline's point as an origin when p > 0.05, when bootstrap support for the nearest population is below 70%, when dropping one population moves it more than 2,000 km, or when it lies on the edge of the search grid. It then says so under the caveats, names no nearest population and marks nothing on the map.

Outputs: `genotype_qc_samples.tsv`, `genotype_qc_populations.tsv`, `genotype_qc_summary.json`, a figure in the report, and Excel sheets `Genotype_QC_samples` / `Genotype_QC_populations`. `--skip_genotype_qc` turns it off.

## Model comparison: bottlenecks, migration, robustness of the topology

```bash
--model_structures '1,1,1;1,2,2' --test_migration
```

A GADMA structure gives the number of time periods before the first split, between the splits, and after the last split. `1,1,1` is constant size within each period. `1,2,2` adds a second epoch after each split, so a lineage can be founded small and then change size. Every candidate topology is fitted under every structure, plus a no-migration variant of each with `--test_migration`. All fits share one SFS per topology, and all fits in a population set are ranked together by CLAIC, which penalises the extra parameters. On the best topology the report states:

- **Size-change test:** for example `st122` vs `st111`. ΔCLAIC > 4 supports the extra epochs, which is the evidence for a founder bottleneck. Below 4 the report recommends the simpler model and says the data do not justify a size change.
- **Founder events** are reported only when a population was founded small (relative to its source) *and* grew at least 1.5-fold afterwards in the best model. A population that is simply small throughout (one constant epoch) is reported as small, not as a founding bottleneck.
- **Migration test:** each structure against its no-migration variant.
- **Topology robustness:** whether the same topology wins under every model.
- **Founder events:** each split's founding size as a percentage of the source population, from the best fit. A small founding fraction counts as a bottleneck only when the size-change test also supports it.

## Old museum specimens

Give a table of collection years (`sample,year`; `N/A` is allowed and those specimens are kept):

```bash
--sample_years sample_years.csv --old_sample_year 1950
```

`OLD_SAMPLE_SENSITIVITY` then recomputes diversity, Tajima's D and ψ with all specimens and with only those from 1950 on. Both versions are projected to the same sample size, so differences are not a sample-size effect. It flags:

- Tajima's D shifts > 0.25, or any sign change, which would flip an expansion vs bottleneck reading;
- diversity changes > 15%;
- ψ pairs whose direction or significance changes;
- old specimens with excess C→T/G→A among their private singletons, a DNA-damage proxy needing no BAMs;
- **per-specimen ψ** on all SNPs vs transversions only (`sensitivity_specimens.tsv`). Damage adds false derived alleles at sites shared with other specimens. That pulls an old specimen's ψ *toward* the source, so the test is two-sided: |z| > 3 relative to modern specimens. With `--sample_coords`, each specimen's TDOA origin is also recomputed without it. A shift larger than the CI half-width (or 250 km) is flagged.

The Tajima's D and diversity shifts come with **standard errors** from a paired block bootstrap. The same genomic blocks are resampled for the all-specimen and modern-only estimates. A shift with |z| ≥ 2 is flagged even when it is below 0.25.

For a full rerun of everything without old specimens, including GADMA, add `--exclude_before 1950` with a different `--outdir`; QC then removes them.

## Parameter uncertainty

`BUILD_SFS` writes `--n_bootstrap` spectra by resampling genomic blocks of `--bootstrap_block_bp` (aim for ≥ 50 blocks genome-wide). These are used by `GADMA_CI` for the CLAIC and for **Godambe 95% confidence intervals** (Coffman et al. 2016) on every split time, size and migration rate of each best model. CIs come from the exported demes graph, so they work for any model structure. The ancestral size is the fixed reference. A CI wider than 10-fold flags a parameter the data cannot pin down. A fit with a misidentification parameter gets an interval for it too; only if its value cannot be read is the spectrum folded. Model evaluations run in parallel over the task's CPUs.

**When Godambe fails** (the best model is not at an optimum, or the information matrix is not positive definite), `GADMA_CI_REFIT` (`--ci_refit`, default on) gives each set's best model intervals anyway. The best model is chosen exactly as in the report:
1. **Re-optimise:** GADMA's parameters are polished by a bounded local optimisation (L-BFGS-B, within 100-fold of GADMA's values) on the observed spectrum. A GADMA run that did not converge usually stopped short of the optimum.
2. **Godambe at the new optimum**, if it is one.
3. Otherwise, **bootstrap refits:** the model is re-optimised on `--ci_refit_bootstraps` (20) block-bootstrap spectra, and the intervals are estimate × exp(±1.96 SD of log-estimates). Block bootstraps carry the linkage between SNPs, so these intervals are valid for linked SNPs. Parameters whose refits pile up at the search bound are flagged: their interval is open on that side.

Every interval records how it was obtained (`ci_method`: Godambe, Godambe (re-optimised), bootstrap refit). If the refits hit `--ci_refit_maxiter` (200; the re-optimisation on the data gets 3×) before converging, the report warns that the intervals are probably too narrow, because a refit stopped early stays near its starting point. When re-optimisation improved the likelihood, the split timeline uses the re-optimised point the interval is centred on, and the report says by how much GADMA had stopped short. Cost: one task per population set, and none when Godambe worked. Each likelihood evaluation takes about 1 s for 3 × 10 samples (longer for larger samples). In a test with 17 parameters on 2 CPUs, re-optimisation (5 iterations) plus Godambe plus 2 bootstrap refits took 18 min, so full settings take hours per set. Lower `--ci_refit_bootstraps`, or set it to 0 for re-optimisation only. Sheet `GADMA_CI_refit`.

## Separate introductions: how many lineages does each region hold?

`INTRODUCTIONS` (part of the structure step; `--skip_introductions` to omit) asks whether a region was colonised once or several times, from the samples themselves:

- **Sample tree.** Allele-sharing distance between every pair of samples over all SNPs (haploid samples count as one copy), neighbour joining, rooted on the outgroup samples, with support from `--introductions_bootstrap` (100) trees on block-bootstrapped genomic blocks (`--bootstrap_block_bp`). For each region:
  - **clades:** the maximal clades holding only that region's samples. One clade fits a single introduction. k clades need at least k introductions if lineages never moved back out of the region;
  - **split support:** the bootstrap support of the best-supported clade that joins some, but not all, of the region's samples with samples from elsewhere. This is the evidence that counts: ≥ 0.95 strong, ≥ 0.70 moderate. A poorly placed sample (an old specimen with much missing data) often splits a region in some bootstrap trees (`p_clades_ge2`), but it rarely forms a well-supported clade with another region;
  - the same on **transversions only** when there are ≥ 2,000 of them, so DNA damage cannot drive the result.
- **Source of each sample.** Outgroup f3(Out; sample, region) measures the drift a sample shares with each region (its own region without it). The closest other region is its most likely source, tested against the next one with f4(Out, sample; B, A) (block-jackknife z). Samples of one region assigned to different sources point to introductions from different places. Samples closer to another region than to their own (z > 3) are listed as candidate separate introductions or mislabels.

Reading it:
- For the **region of origin**, several clades mean several old lineages, not introductions. The analysis does not decide which region is the origin; ψ, the cline and GADMA do.
- **Repeated introductions from one source** separate only if the source was structured enough that the introduced groups came from different branches of it. Otherwise they look like one lineage here, and a large founding size in GADMA is the better clue.
- **Relatives** (siblings, parents and offspring) form tight clades of their own. That does not add lineages unless they split the region.
- The tree is forced to branch in two. An admixed sample sits between its sources, usually with low support.

Tested on simulations (msprime) of a region founded twice, from two sources, against once from one source. With two sources, the region split into two clades, each joined to its source with 100% support, and every sample was assigned to its true source. With one, it was one lineage (best split support 0.06), and every sample was assigned to the one source.

### Dating each introduction

When a region holds more than one lineage (moderate or strong evidence), each of its clades becomes a lineage, `<region>_L1`, `_L2`, … (largest first), and is dated two ways:

1. **GADMA fit per lineage (`LINEAGE_DATING`, `--lineage_dating`).**
   - **Source:** the population most of the lineage's samples share most drift with (outgroup f3), recomputed with the lineage labels. A lineage of another split region can be the source; lineages of the same region cannot.
   - **Fit:** each lineage with at least `--lineage_min_samples` (3) samples is fitted with its source as a two-population GADMA model. The default structure is `--lineage_structure 1,2`: one period before the split and two after, so the lineage can be founded small and then grow. A founder bottleneck is then not read as extra time.
   - **Settings:** the same SNPs, units, bootstraps, Godambe CIs and GADMA settings as the main fits.
   - **Dates:** the split time is dated like the main splits: generations, years, calendar years and P(after `--dating_threshold_year`), with the mutation-rate and generation-time ranges.
2. **The oldest collection year** of the lineage's specimens (`--sample_years` or the samplesheet `year`) is a hard bound: the lineage cannot have arrived later. The report compares the two:
   - *consistent*;
   - *bounded by the oldest specimen*, when the fitted interval runs past it, so the date narrows to the interval's start through that year;
   - *CONFLICT*, when the whole fitted interval is after the oldest specimen. Either the split is underestimated, for example because museum specimens are treated as contemporary, or that specimen belongs elsewhere.

Read the dates with three things in mind:
- **The split is from the *sampled* source.** If the true source was an unsampled population, the introduction is younger than the split.
- **Small lineages give wide intervals.**
- **The museum-bias correction is not applied to lineage fits.** The oldest-specimen bound covers the same concern from the other side.

Lineages too small to fit get only the year bound.

Outputs: `structure/introductions_lineages.tsv` (members, source, oldest year), `introductions_lineage_popmap.txt` and `_lineage_sets.txt` (what was fitted), the fits under `gadma/lineage_<source>-<lineage>/`, `report/lineage_dates.tsv`, and the sheets `Lineages` and `Lineage_dates`.

Outputs: `structure/introductions_tree.nwk` (with support), `_regions.tsv`, `_clades.tsv`, `_sample_sources.tsv`, `_summary.json`, the tree figure in the report, and the sheets `Introductions`, `Introduction_clades` and `Sample_sources`.

## Population structure

- **f-statistics** (`STRUCTURE_FSTATS`): admixture f3 (z < −3 = admixed), outgroup f3 (shared drift), and f4/D for every quartet, with outgroup-rooted readings ("X closer to Y"). SEs come from a block jackknife.
- **ADMIXTURE** for K = 1..`--admixture_kmax`, with cross-validation, on the LD-thinned SNPs. The outgroup is excluded, along with SNPs that are then uncalled or invariant in every ingroup sample (ADMIXTURE stops on a SNP with no genotypes).
- **TreeMix** for m = 0..`--treemix_max_m` migration edges, rooted on the outgroup, with jackknife SEs. The reported model is the smallest m explaining ≥ 99.8% of the variance.

## Order of branching, arrivals and origin: DIYABC Random Forest

With `--demography diyabc` the question is not "which model fits best" but "which history makes data like these". It suits foundings that are recent and small, where the trees GADMA compares fit almost equally well.

1. **Histories (`DIYABC_PREPARE`).** They are grouped by what they claim, and every claim gets the same number of simulations. Every population is founded by few individuals (100–20,000) and recovers within 10–90 generations.

   **Unsampled populations.** Most places a species passed through are usually missing from the data. So no claim says that one sampled population came straight from another: each groups direct foundings with histories that pass through places nobody sampled.

   | Claim | Histories it groups |
   |---|---|
   | *X branched off first* (one claim per region) | An unsampled place reached from the source founded X and later the other two; or founded X and a second unsampled place, from which the other two came; or X founded the others one after the other (both orders); or one of the others founded X and then the third (both ways round) |
   | *All at about the same time* | An unsampled place founded all three at once |
   | *More than one arrival* | All came from the source separately; or two share an arrival and the third came by itself, from the source or from an unsampled relative of it |

   With two regions there is no order of branching. The claims are then *one arrival* (an unsampled place founded both, or either founded the other) and *more than one arrival*. `--diyabc_second_arrival X` adds to every claim a history in which X received a second, recent arrival making up 10–90% of its gene pool.

   **Origin (`--diyabc_test_origin`)** is a comparison of its own. The regions descend from one ancestor nobody sampled. *Near the source*: that ancestor came from the source. *Near the regions*: the source came from it, and it may have crashed afterwards, so that a crash in the regions is not by itself evidence that they were founded from elsewhere. *Elsewhere*: both came from a third place.
2. **Data.** SNPs called in at least 4 genome copies per population, minor-allele frequency ≥ `--diyabc_min_maf` (0.05; the simulations apply the same limit), at most one per `--diyabc_min_distance` (4 kb), at most `--diyabc_max_snps` (10,000). With haploid samples, every genome copy is entered as its own haploid.
3. **Simulations (`DIYABC_SIMULATE`).** `--diyabc_simulations` (36,000) data sets per run with DIYABC's coalescent simulator, parameters drawn from wide priors.
4. **Votes (`DIYABC_FOREST`).** abcranger grows a random forest on DIYABC's summary statistics (130 for four populations: diversity, distances, F<sub>ST</sub>, f3, f4, admixture) plus linear discriminant axes, once for the claims and once for the single histories. The probability that the winner is right comes from a second forest trained on the first one's errors (Pudlo et al. 2016).
5. **Does it fit?** A run counts only if at most 10% of the data's statistics lie outside the central 99% of the simulated values, and at least 1% of the winning claim's simulations lie as far from the centre as the data on the first 12 principal axes.
6. **Ruling out.** For each claim, the share of its own simulations that got as few votes as the data gives it. Below 1% in every run that fits, the claim is ruled out.

**Verdicts.** A claim is well supported when it wins every run, every run fits, and it reaches 80% of the votes and a probability of 0.95 in the main run (70% and 0.80 in the others). It is favoured when it wins every run that fits and reaches 70% and 0.80 in the main run. Both numbers are needed because the probability is too optimistic when votes are split: winners with under 60% of the votes were right in 11 of 24 held-out cases, where their mean probability was 0.74. An origin is called favoured at most.

**Tested: order of branching.** On the 15,000 data sets of one comparison (26 specimens in four populations, 4,000 SNPs, five claims, a second arrival allowed), each judged by the trees that had not seen it:

| Share of votes | Data sets | Winner right |
|---|---|---|
| 80% or more | 59% | 99% |
| 70–80% | 10% | 87% |
| 50–70% | 18% | 73% |
| under 50% | 12% | 52% |

*More than one arrival* was recognised in 97% of cases, and with two regions one arrival and several were told apart in 99% (9,000 data sets). A wrong claim was ruled out in 75% of cases, the true one in 1%. Another simulator (msprime) then made 28 data sets in which the regions left a chain of four unsampled places, one after the other and well apart in time, after an arrival from an unsampled relative of the source; in 8 of them the regions also exchanged migrants. The region that left first won all 28, with 79–100% of the votes.

**Tested: origin.** The three origins leave more similar data. On 9,000 simulated data sets the right one won in 57% (a guess: 33%). Winners with 70% of the votes or more were right in 81% of cases, but only 11% of data sets got there. So the report never calls an origin more than favoured. On the 28 data sets above, whose source had been near the sampled one, *near the source* won 21 and *elsewhere* 7, mostly with under 70% of the votes; none went to the regions. Adding an outgroup to the simulations did not help.

**Limits.** The method knows only the histories it is given. *Branched off first* says whose line separated first, not which region was reached first. Its simulator cannot model migration that goes on for long. Times and sizes are relative: SNPs chosen to be variable carry no clock.

## Haplotype checks: crashes and founding events

`HAPLOTYPE_CHECKS` reads recent history from long stretches of genome, which allele frequencies ignore. If few founders carried a population, its members inherited the same long pieces; recombination and new mutations cut them up a little more every generation.

- **Every region that passed the QC** is included, also those a refinement leaves out of the models.
- **Within specimens:** stretches without a heterozygous site and with at least 20 genotyped SNPs (runs of homozygosity; McQuillan et al. 2008), as the share of the genome in long stretches. Diploid samples only.
- **What counts as long** is read from the data, because it depends on the species: 20 kb without a heterozygote is unusual where every 50th base varies, and everyday in a mammal. The pipeline takes the shortest length on a ladder from 20 kb to 10 Mb at which such stretches fill at most 10% of the genome in the most diverse population (its median specimen), and which holds at least 40 SNPs on average. `--haplotype_length` sets it instead. The other distances scale with it: shares are measured at 0.5, 1, 2.5 and 5 times this length. If much of the reference lies in contigs too short for it, or if even the most diverse population is mostly identical stretches (selfing, or haploid samples called as diploid), the report says so.
- **Between specimens:** stretches in which two specimens never show opposite homozygotes, so they can share a copy. A mismatch with no other within a quarter of the long length counts as a genotyping error.
- **A crash** is reported where the median specimen has at least 5 points more of its genome in long stretches than in the most diverse population, the baseline.
- **Relative age.** If a share *f* of the genome traces back to one crash *t* generations ago, the share lying in stretches longer than *L* is f(1 + λL)e<sup>−λL</sup> with λ = 2*t*(recombination + mutation rate) (cf. Palamara et al. 2012). λ is fitted to the excess over the baseline in each specimen; ratios of the medians compare ages. After a very recent crash the stretches outgrow the lengths above, so the fit moves to longer ones until the share falls with length. In simulations, crashes of the same age gave ratios of 0.7–1.8 and one half as old 0.35–0.59, so only ratios below 0.55 or above 1.8 are called different.
- **Generations** need `--recombination_rate`. Simulated crashes of 550–1,500 generations came out within a factor of 1.7. Without a rate the report gives only an upper limit: at zero recombination, new mutations alone would have broken older stretches.
- **One crash or several.** Two crashed populations share old stretches as well, so what each shares with the baseline population is subtracted first. The rest, between them, is divided by the rest within them. At 0.8 or more they went through one crash and then spread; at 0.35 or less through separate ones; in between, a chain of foundings or later mixing is likely. In ten simulated histories, populations with one crash gave 0.92–1.13 and populations with separate ones 0–0.17; neighbours in a chain of foundings (the bundled test data) gave 0.17–0.80.
- **In a genome like a mammal's** (simulated: 180 Mb, a SNP every 600 bp, 1 cM/Mb) the length chosen was 50 kb. Crashes 25, 100 and 400 generations ago came out as 20, 80 and 260, and in three simulated histories one shared crash and a separate one were told apart each time.
- **Flags.** A specimen with at least 1.4 times the heterozygosity of its population, and 1.1 times that of the most diverse one, is flagged as mixed: two individuals in one extract, or a cross. One with at least 10% of its genome, and three times its population's median, in stretches over five times the long length is flagged as inbred. Both are left out of the medians.

**Limits.** An age is that of the last time numbers were low: in the bundled test data, populations founded 1,900–4,000 generations ago that stayed small look at most 850–1,150 generations old. Several arrivals from the same small source population look like one. A region with few SNPs looks identical by chance; the outgroup comparison shows how much of that there is. Missing heterozygotes in low-coverage specimens lengthen stretches, so compare with the genotype QC.

## Caveats worth taking seriously

- **Clonality / selfing.** SFS methods assume random mating within populations. Clone correction keeps one representative per MLG; the r̄d test then flags populations whose remaining genotypes still show clonal or inbred structure. Treat a bottleneck inferred for a flagged population as unconfirmed.
- **Polarisation.** `--ancestral ref` with a reference genome from one ingroup isolate biases ψ toward that isolate's population. Prefer an outgroup species or reconstructed AA.
- **Sampling geometry.** If populations lie roughly on a line, TDOA can only say the origin is "beyond" one end. A best point on the edge of the search grid is a direction and not a location, so the report lists it as a caveat, not as an answer. The order of the populations by ψ does not depend on it.
- **Populations across the Pacific.** The origin grid follows the shortest arc of longitude holding the populations, so a set with Fiji (178° E) and the Americas is searched across the Pacific and not the long way round. Bootstrap intervals in longitude are taken around their circular mean and given as [west, east]; across 180° the west bound is numerically larger. The report's maps are drawn in one continuous frame centred on the populations, and ancestral demes are placed at the circular mean of their descendants' longitudes.
- **Single expansion assumption.** Multiple introductions, admixture between expansion fronts, or human-mediated long-distance movement violate TDOA. The [introductions analysis](#separate-introductions-how-many-lineages-does-each-region-hold) tests for the first.
- **GADMA limits.** Structure models support ≤ 3 populations (use several overlapping `--pop_sets`). GADMA is stochastic: inspect agreement among repeats in each `gadma/<set>/<run>/GADMA.log`; increase `--gadma_repeats` if they disagree.
- **Population-tree placement on the map.** Ancestral demes are drawn at the origin estimate (root) or at the centroid of their descendants — a visual aid, not an inferred location.

## Validation

**QC:** on a test VCF with planted problems, the QC stage removed the clone (MLG001), the 72%-missing sample, and the sample absent from the popmap; flagged the mislabelled P4 individual; dropped the 2% of sites with paralog-like depth; and masked low-GQ genotypes without discarding their sites (104,621 → 102,921 sites, all still polymorphic). Haploid-called-as-diploid data trigger the ploidy warning, and `--ploidy haploid` halves the chromosome counts as expected.

**Tajima's D** matches tskit exactly on simulated bottlenecked (+0.485) and constant-size (+0.098) populations. **Transversions-only** removes all four transition types and keeps all six transversion types. With the origin search restricted to P1–P4, both the population-level and per-specimen TDOA place the start of spread at P1, the true entry point into that region.

**Inference:**
On the bundled simulation (true origin P0, expansion P0→P4), ψ recovers the exact expansion order (all pairwise |z| > 6), the diversity cline gives r = −0.99, and the true GADMA topology `(P0,(P2,P4))` is preferred over both alternatives by > 20,000 log-likelihood units when scored against the simulated SFS.

**Variant calling (`-profile test_calling`, real GATK 4.6.1, bwa-mem2 2.2.1, fastp 0.23.4):** 12 simulated samples at 10×, two of them historical, 1,888 true SNPs.
- The joint VCF recovered 98.3% of the true SNPs, at 96.3% precision before QC, with 98.5–99.8% genotype concordance per sample (historical samples 98.5% and 99.3%). The VCF QC then removed a further 1% of sites (19 of 1,927) by the GATK hard filters and QUAL.
- Damage was measured correctly. Historical samples had a terminal C→T rate of 0.27–0.28 (simulated 0.30, decaying over ~5 bp) and G→A 0.27 at the 3′ end; modern samples were flat (≤ 0.003). The median merged fragment was 61 bp (simulated 60).
- End masking works. Without it (`--damage_mask_bp 0`), 124 false C→T/G→A SNPs private to the two historical samples entered the VCF, and precision dropped to 90.6%. With a fixed 3 bp mask, 6 remained; with the default, which measures each sample's damage, 3.
- One sample on two lanes was merged into one sample. One historical sample was recognised from its year alone (`is_historical` blank, collected 1935).

**The same test, with PCR duplicates, several libraries and a contaminated sample:**
- **Libraries:** with its two libraries named, the historical sample's duplicate rate was 24.0% (simulated PCR duplicate rate 23.1%). Labelled as one library, it was 25.5%: real molecules from different libraries were being discarded.
- **Automatic damage mask:** it chose 7 bp for both historical samples (the simulated damage still exceeds 1% at position 7) and 0 bp for all modern ones. Damage-type false SNPs private to the historical samples fell from 6 (fixed 3 bp) to 3.
- **Mixture check:** it flagged the 25%-contaminated sample (robust z = 6.9; 36% lopsided hets vs 15% expected) and nothing else.
- **Reference bias:** no trend was reported, which is correct here because the reference is ancestral to all populations (ρ ≤ 0.31, p ≥ 0.37).
- **Callable length:** π per callable bp for the large population was 0.0039, against the simulated θ = 4Neμ = 0.004. GADMA ran in absolute units with the 91 kb callable length taken from the GVCFs. The tiny test fits did not converge, so their times are not a dating test.
- **Thinning:** at 2 kb it kept 3.8% of SNPs, and the factor reached the SFS.
- **GVCF input:** a sample supplied as an existing GVCF, without index, gave identical calls.

- **Merged fragments:** both-end duplicate marking brought the historical samples' duplicate rate from 24.0% / 25.9% to 22.7% / 23.0% (simulated 23.1%), raising their usable depth from 9.6–9.8× to 9.95×. On duplicate-free merged reads, MarkDuplicates had marked 3.5% and both-end marking 0.06%.
- **BAM input:** a BAM holding both libraries of a sample kept them (24.0% duplicates, as for the FASTQ route with MarkDuplicates alone).

**Long-run machinery (real GADMA runs on the test data):**
- A fit killed twice (once before its first new checkpoint) and then resumed reported 2 resumes and the runtime of all three attempts. Its convergence plot covered all three log segments, with the resumes marked.
- Rerunning with identical inputs reused the finished fit in 1.4 s.
- The refactored Godambe step reproduced the previous intervals exactly (same logL, CLAIC and gradients).
- On a non-converged best model, the fallback raised the log-likelihood by 104 units by re-optimising, found that Godambe still failed there, and produced bootstrap-refit intervals. It also warned that the capped refits make those intervals too narrow.
