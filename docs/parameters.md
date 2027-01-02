# myco-bradshaw/nf-demorigin pipeline parameters

Demographic modelling with GADMA2 and inference of geographic origin and spread from a population VCF or from reads (GATK4)

## Input/output options



| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `vcf` | Population VCF (bgzipped or plain). Biallelic SNPs are kept; haploid and diploid GTs both work. Give this or --input. | `string` |  |  |  |
| `input` | Samplesheet (.csv or .tsv) to call variants from instead of --vcf: sample,population,fastq_1,fastq_2,bam,is_historical,year (one row per lane/library/BAM). Needs --reference. <details><summary>Help</summary><small>Rows with the same sample are merged before duplicate marking. is_historical blank = year < --old_sample_year. The popmap (and, without --sample_years, the sample years) are built from it.</small></details>| `string` |  |  |  |
| `popmap` | Tab/space separated: sample<TAB>population (GADMA popmap format), one line per sample. Population names: letters, digits and _, starting with a letter. Optional with --input (built from the samplesheet). | `string` |  |  |  |
| `pop_coords` | CSV with header population,latitude,longitude (decimal degrees). Needed by the search for the geographic origin; not when the --populations table has latitude and longitude columns, or with --skip_origin. | `string` |  |  |  |
| `populations` | Populations to analyse; the others in the popmap or samplesheet are ignored (with --input their samples are not mapped either). The outgroup population is always kept. Either a comma-separated list ('PopA,PopB,PopC'), a file with one name per line, or a table (.csv/.tsv) with a header holding 'population' and optionally include (yes/no), latitude, longitude, role (ingroup/outgroup) and origin (yes/no). Coordinates in the table replace --pop_coords; its outgroup and origin columns must match --outgroup_pop and --origin_pops (scripts/demorigin_setup.py sets them from the table). <details><summary>Help</summary><small>Template: assets/populations_template.csv. Population names must match the popmap / samplesheet exactly; a name no sample has stops the run with the list of names present.</small></details>| `string` |  |  |  |
| `exclude_samples` | Samples to leave out of every analysis: a comma-separated list or a file with one sample name per line (first column; a 'sample' header is skipped). With --input they are not mapped either. | `string` |  |  |  |
| `outdir` | Output directory. | `string` | results | True |  |
| `refine_populations` | Population refinement for the models: off, auto, a previous run's results folder, or a samples table <details><summary>Help</summary><small>The population models (GADMA, psi/TDOA, the diversity cline) assume each population is one randomly mating group. 'auto' splits regions holding several introduced lineages and leaves out populations too small to model, using this run's introductions and sample QC (needs the structure and introductions steps, so not with --pilot). A previous run's --outdir does the same from that run's files. A samples table (refined_samples.tsv) is used as it is. 'off' keeps the populations as given.</small></details>| `string` | off |  |  |
| `refine_split_evidence` | Split a region into lineages at this introductions evidence or stronger (accepted: `moderate`\|`strong`) | `string` | moderate |  |  |
| `refine_min_samples` | Smallest population the models keep (relatives counted once with --remove_relatives) | `integer` | 3 |  |  |
| `refine_drop_regions` | Comma-separated regions to leave out of the models | `string` |  |  |  |
| `refine_keep_regions` | Comma-separated regions never to split | `string` |  |  |  |
| `population_refinement` | Older name of --refine_populations <samples table> | `string` |  |  | True |

## Ancestral-state polarisation



| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `ancestral` | How ancestral alleles are identified. Leave unset for auto: 'aa' when --outgroup_genomes is given, 'outgroup' when --outgroup_pop is given, otherwise 'none' (folded SFS, no psi). (accepted: `outgroup`\|`aa`\|`ref`\|`none`) | `string` |  |  |  |
| `outgroup_pop` | Population name in the popmap that holds outgroup samples (excluded from analyses). | `string` |  |  |  |
| `reference` | Reference FASTA the VCF was called against (needed with --outgroup_genomes). | `string` |  |  |  |
| `outgroup_genomes` | CSV with columns name,type,file_1,file_2 (type: assembly | reads | bam). Each outgroup is aligned to --reference and its base at every SNP becomes INFO/AA; no variant recalling. | `string` |  |  |  |
| `outgroup_min_depth` | Minimum read depth for a read-based outgroup base. | `integer` | 3 |  |  |
| `outgroup_min_mapq` | Minimum mapping quality of outgroup alignments. | `integer` | 20 |  |  |

## Final filtering



| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `max_missing` | Optional global cap on the fraction of missing genotypes per site (applied after the per-population filter). | `number` |  |  |  |
| `thin_all` | Also use the LD-thinned SNP set for the SFS, GADMA, psi and diversity. By default those use every SNP, since their block bootstraps and CLAIC account for linkage; thinning then applies to ADMIXTURE, PCA, TreeMix and the clonality test only. | `boolean` | False |  |  |
| `thin_window` | bcftools +prune window for LD thinning (e.g. 10kb). Empty/null disables thinning. | `string` | 10kb |  |  |
| `transversions_only` | Keep only transversion SNPs, removing C<->T and A<->G changes that carry postmortem deamination damage in museum/historical specimens. | `boolean` | False |  |  |
| `min_pop_call_rate` | Keep a site only if every ingroup population has at least this fraction of its samples genotyped. Replaces the global missingness filter, so low-coverage specimens only cost sites in their own population. | `number` | 0.5 |  |  |

## Demographic method and DIYABC Random Forest

Which demographic method(s) to run, and the settings of DIYABC Random Forest (GADMA has its own group below).

| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `demography` | Demographic method(s): gadma, diyabc, 'gadma,diyabc' or none. <details><summary>Help</summary><small>gadma fits trees, population sizes, split times and migration to the site frequency spectrum. diyabc (DIYABC Random Forest) simulates data under candidate histories of two or three regions and asks which the data resemble: in which order the regions branched off, after one arrival or several, and (--diyabc_test_origin) where they came from. It needs --diyabc_source and --diyabc_regions, takes hours instead of days, gives no dates and cannot model migration that goes on for long. The haplotype checks, psi/TDOA and the diversity cline run whatever is chosen.</small></details>| `string` | gadma |  |  |
| `diyabc_source` | Population nearest to where the regions were colonised from. <details><summary>Help</summary><small>The histories let places nobody sampled lie between it and the regions. --diyabc_test_origin tests the choice.</small></details>| `string` |  |  |  |
| `diyabc_regions` | The two or three populations whose spread is asked about, e.g. 'A,B,C'. <details><summary>Help</summary><small>With three, the claims compared are which one branched off first, all at about the same time, and more than one arrival. With two: one arrival or more. Each claim groups direct foundings with histories that pass through unsampled places. For more regions, or other histories, give --diyabc_scenarios.</small></details>| `string` |  |  |  |
| `diyabc_second_arrival` | One of the regions that may have been colonised twice: adds such a history to every claim. | `string` |  |  |  |
| `diyabc_test_origin` | Also test where the populations come from: near the source, near the regions, or elsewhere. <details><summary>Help</summary><small>A second comparison with its own simulations, so DIYABC takes twice as long. It sees which population lost least diversity, so 'near the source' means the source or an unsampled population much like it.</small></details>| `boolean` | False |  |  |
| `diyabc_scenarios` | Your own histories, instead of --diyabc_source and --diyabc_regions. <details><summary>Help</summary><small>A text file with the sections [populations], [scenario GROUP | NAME], [priors] and [conditions] in DIYABC's scenario language. Every run writes the file it used to diyabc/scenarios.txt: edit a copy.</small></details>| `string` |  |  |  |
| `diyabc_simulations` | Simulated data sets per run, shared equally between the claims compared. | `integer` | 36000 |  |  |
| `diyabc_max_snps` | Largest number of SNPs simulated and compared (drawn at random when more pass). | `integer` | 10000 |  |  |
| `diyabc_min_distance` | Smallest distance between two SNPs, in bp (the method assumes unlinked SNPs). | `integer` | 4000 |  |  |
| `diyabc_min_maf` | Smallest minor-allele frequency. Rarer variants hold most of the calling and DNA-damage errors; the simulations apply the same limit. | `number` | 0.05 |  |  |
| `diyabc_trees` | Trees per random forest. | `integer` | 1000 |  |  |
| `diyabc_sensitivity` | Repeat the analysis without old specimens, without damage-type SNPs and without specimens flagged as mixed, where each applies. <details><summary>Help</summary><small>Old specimens: collected before --old_sample_year (needs collection years). Damage-type SNPs: C/T and G/A. Mixed: flagged by the haplotype checks. A claim counts as well supported only when every run agrees.</small></details>| `boolean` | True |  |  |
| `diyabc_drop_samples` | Comma-separated samples to leave out of one extra run. | `string` |  |  |  |
| `diyabc_simulator` | An already compiled DIYABC simulator (the program 'general'). <details><summary>Help</summary><small>Without it the simulator is compiled once from its source on GitHub, which has no conda package. The source is downloaded by the machine Nextflow runs on, not by the compute nodes.</small></details>| `string` |  |  |  |

## GADMA options



| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `pop_sets` | Population sets (<= 3 populations each) separated by ';', e.g. 'A,B,C;A,D,E'; or 'auto' for trios that fit every pair of populations together at least once, overlapping for the cross-set checks. | `string` |  |  |  |
| `topologies` | Which rooted trees GADMA fits for each set of three populations. all: the three possible trees, compared by likelihood. supported: only the tree the check before the fits supports (TREE_CHECK), a third of the jobs; all three when that check is not clear. fixed: the order given in --pop_sets, whose first population splits off first. (accepted: `all`\|`supported`\|`fixed`) | `string` | all |  |  |
| `tree_min_support` | Share of the block-bootstrap spectra that must give the same closest pair, by both statistics of the tree check, for its tree to count as clear (and to be fitted alone with --topologies supported). | `number` | 0.95 |  |  |
| `projections` | Chromosomes each population's spectrum is projected to, one number per population in the order of the set ('20,20,16'); every set then needs as many populations. Default: chosen per population (sample size x sites kept). | `string` |  |  |  |
| `engine` | SFS engine GADMA fits the models with: moments (default) or dadi. (accepted: `moments`\|`dadi`) | `string` | moments |  |  |
| `initial_structure` | GADMA initial structure, e.g. '1,1,1'. | `string` |  |  |  |
| `final_structure` | GADMA final structure, e.g. '2,1,1'. | `string` |  |  |  |
| `only_sudden` | Sudden size changes only. | `boolean` | False |  |  |
| `no_migrations` | Disable migration. | `boolean` | False |  |  |
| `symmetric_migrations` | Force symmetric migration. | `boolean` | False |  |  |
| `local_optimizer` | GADMA local optimizer. | `string` | BFGS_log |  |  |
| `gadma_repeats` | Independent GA repeats per fit (also = cpus requested). A fit is interpreted only when enough of them reach the same best log-likelihood (--min_repeats_agree). | `integer` | 10 |  |  |
| `linked_snps` | Tell GADMA the SNPs are linked (it then does not score its repeats by AIC, which assumes unlinked SNPs; GADMA_CI computes the CLAIC from the --n_bootstrap spectra). Default: true, since the SFS uses every SNP; false with --thin_all (and --thin_window) or with fewer than 2 bootstrap spectra. | `boolean` |  |  |  |
| `mutation_rate` | Mutation rate of your organism, per site per generation. There is no default: without it GADMA's split times are relative (comparable between population sets, but not generations or years). <details><summary>Help</summary><small>Published rates differ a hundredfold between organisms; docs/usage.md, 'Which mutation rate?', lists some. Give its uncertainty with --mutation_rate_range.</small></details>| `number` |  |  |  |
| `sequence_length` | Legacy: one fixed sequence length for every population set. Times are then NOT comparable across sets; prefer --callable_length. | `integer` |  |  |  |
| `callable_length` | Genome-wide callable length in bp (variant + invariant sites passing the same filters as the VCF). With --mutation_rate gives absolute times; each fit uses callable_length x the fraction of VCF SNPs its SFS kept, so all sets share one time scale. | `integer` |  |  |  |
| `generation_time` | Generation time in years. | `number` |  |  |  |
| `time_units_drawing` | Time units in model plots. (accepted: `years`\|`kya`\|`generations`) | `string` | years |  |  |
| `model_criterion` | Which of GADMA's best models is reported. aic: the best AIC with unlinked SNPs; with linked SNPs (the default) the best log-likelihood, since GADMA's own CLAIC is not usable. logLL: always the best log-likelihood. (accepted: `aic`\|`logLL`) | `string` | aic |  |  |
| `gadma_extra_params` | Text file of extra GADMA parameter lines appended verbatim. | `string` |  |  |  |
| `ancestral_misid` | When alleles are polarised, let GADMA estimate the ancestral-misidentification rate (recommended with a single outgroup). | `boolean` | True |  |  |
| `n_bootstrap` | Block-bootstrap spectra per run (used for CLAIC with linked SNPs and for parameter CIs). 0 disables both. | `integer` | 100 |  |  |
| `bootstrap_block_bp` | Bootstrap/jackknife block size in bp. Aim for >= 50 blocks genome-wide. | `integer` | 500000 |  |  |
| `skip_ci` | Skip Godambe confidence intervals for GADMA parameters. | `boolean` | False |  |  |
| `model_structures` | Semicolon-separated GADMA final structures to compare, e.g. '1,1,1;1,2,2'. Each topology is fitted under each; structures whose length does not match a set's population count are skipped for that set. | `string` |  |  |  |
| `test_migration` | Also fit a no-migration variant of every structure (migration test by CLAIC). | `boolean` | False |  |  |
| `ci_refit` | For each set's best model without complete Godambe CIs: re-optimise locally and recompute Godambe CIs; if that fails, refit on bootstrap spectra. | `boolean` | True |  |  |
| `skip_museum_bias` | Skip the parametric bootstrap that measures how treating museum specimens as contemporary biases each set's split times (MUSEUM_BIAS). It runs when the fits are in absolute units (--mutation_rate with a callable length), collection years are known and a generation time (or range) is given. | `boolean` | False |  |  |
| `museum_bias_reps` | MUSEUM_BIAS: simulated replicates with the real collection times (and as many contemporary controls). | `integer` | 20 |  |  |
| `museum_bias_sim_bp` | MUSEUM_BIAS: sequence simulated per replicate, in unlinked 1 Mb pieces. | `integer` | 10000000 |  |  |
| `museum_bias_refit` | MUSEUM_BIAS: parameters re-optimised in each refit. 'times' (default) refits the split and epoch times with sizes and migration at the fitted values: the bias is a ratio of split times, and each optimiser step needs one model evaluation per refitted parameter, so this is several times cheaper. 'all' refits every parameter. (accepted: `times`\|`all`) | `string` | times |  |  |
| `museum_bias_maxiter` | MUSEUM_BIAS: L-BFGS-B iterations per refit (started at the fitted model). Each iteration costs one model evaluation per free parameter; lower it to save time on large models. | `integer` | 30 |  |  |
| `museum_bias_recombination_rate` | MUSEUM_BIAS: recombination rate per bp per generation within each simulated piece (affects only the spread between replicates). | `number` | 1e-08 |  |  |
| `ci_refit_bootstraps` | Bootstrap spectra refitted when re-optimisation alone does not give CIs (0 = re-optimise only). | `integer` | 20 |  |  |
| `ci_refit_maxiter` | L-BFGS-B iterations per refit (function evaluations capped at twice this). | `integer` | 200 |  |  |
| `mutation_rate_range` | Plausible range of the mutation rate, 'lo,hi' (per site per generation). Dated split intervals are widened to cover it (times scale with 1/rate). Write small numbers in full or as 1.0e-8 in a params file. | `string` |  |  |  |
| `dating_rate` | Which rate dates the splits. auto: the temporal-signal rate when the dated specimens give a clock, else the given or default range with draws faster than the specimens allow removed; temporal: only the temporal-signal rate; given: the given or default range, ignoring the specimens. (accepted: `auto`\|`temporal`\|`given`) | `string` | auto |  |  |
| `temporal_signal` | Test for a molecular clock in the collection years of dated specimens (--sample_years): slope of derived-allele share on year, block bootstrap, date randomisation; gives a substitution rate per site per year or an upper bound on it. | `boolean` | True |  |  |
| `temporal_block_bp` | Block size (bp) for the temporal-signal bootstrap. | `integer` | 1000000 |  |  |
| `temporal_bootstrap` | Block-bootstrap replicates for the temporal-signal slope. | `integer` | 1000 |  |  |
| `temporal_permutations` | Date randomisations for the temporal-signal tests. | `integer` | 2000 |  |  |
| `temporal_min_span` | Years between the oldest and newest dated specimen needed to test for temporal signal. | `number` | 20 |  |  |
| `temporal_old_min_depth` | Read depth (FORMAT/DP, else summed AD) below which genotypes of specimens collected before --old_sample_year are left out of the temporal-signal test. The test always checks whether derived share follows read depth; this floor tests whether a slope survives on well-covered genotypes. | `number` |  |  |  |
| `generation_time_range` | Plausible range of the generation time in years, 'lo,hi'. Dated split intervals are widened to cover it. | `string` |  |  |  |
| `sampling_year` | Calendar year the split dates count back from (default: the year of the run). Your specimens' median collection year is a sensible choice. | `integer` |  |  |  |
| `dating_threshold_year` | Optional year to compare split dates with (for example a known introduction, settlement or trade date). Each dated split then gets P(after this year) and is reported as after, before, or undecided. Unset: dates are reported without a comparison. | `integer` |  |  |  |
| `min_repeats_agree` | Independent GADMA repeats that must reach the best log-likelihood (within max(1, 0.1% of |logL|)) before a fit's topology, model tests, founder sizes and dates are interpreted. The GADMA step adds batches of repeats until this many agree (--gadma_max_repeats). | `integer` | 3 |  |  |
| `gadma_max_repeats` | While fewer than --min_repeats_agree repeats reach the best log-likelihood, the GADMA step runs further batches of --gadma_repeats (same settings, fresh random starts, each checkpointed) and merges them, up to this many repeats in all. 0 (default): three batches, 3 x --gadma_repeats. Set it to --gadma_repeats to turn the extra batches off. | `integer` | 0 |  |  |
| `founder_tests` | In the CI refit step (--ci_refit), test every size change after a split (founder events) in each set's best model: refit with the population held at one size since the split and compare with an adjusted likelihood-ratio test (Coffman et al. 2016). Results fill support_for_best of the founder rows in model_tests.tsv. | `boolean` | True |  |  |

## Origin inference



| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `psi_downsample` | Chromosomes per population for psi down-sampling. | `integer` | 2 |  |  |
| `psi_bootstrap` | Block-bootstrap replicates for the origin. | `integer` | 100 |  |  |
| `psi_block_bp` | Genomic block length (bp) for the psi, diversity-cline and old-specimen block bootstraps. Blocks span a fixed stretch of genome, whatever the SNP density. | `integer` | 1000000 |  |  |
| `grid_step` | Grid resolution (degrees). | `number` | 0.25 |  |  |
| `grid_margin` | Margin around sampled range (degrees). | `number` | 5.0 |  |  |
| `seed` | Random seed for every resampling and stochastic step (SFS and psi bootstraps, permutations, ADMIXTURE, TreeMix, simulations), so reruns give the same numbers. | `integer` | 42 |  |  |
| `origin_pops` | Comma-separated populations for the geographic origin search (TDOA and diversity cline). psi, Tajima's D and diversity are still reported for all populations. Use to exclude populations reached by long-distance (e.g. human-mediated) jumps. | `string` |  |  |  |
| `sample_coords` | Table with sample,latitude,longitude (CSV or TSV). Adds a per-specimen psi/TDOA analysis within origin_pops; specimens with fewer than psi_downsample chromosomes (e.g. haploid) are skipped. | `string` |  |  |  |
| `grid_margin_max` | While the psi/TDOA or diversity-cline optimum lies on the grid edge, double the margin (up to this many degrees) and search again; 0 = never widen. | `number` | 40.0 |  |  |

## Skip steps



| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `skip_gadma` | Skip the GADMA demographic models (and the steps built on them: CIs, refits, museum bias, lineage dating). The same as leaving gadma out of --demography. | `boolean` | False |  |  |
| `skip_origin` | Skip the origin inference (psi/TDOA and the diversity cline). | `boolean` | False |  |  |

## Generic options



| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `python_container` | Image for python analysis modules (build from containers/Dockerfile). | `string` |  |  |  |
| `help` | Show help. | `boolean` | False |  | True |
| `publish_dir_mode` | Publish mode. (accepted: `symlink`\|`rellink`\|`link`\|`copy`\|`copyNoFollow`\|`move`) | `string` | copy |  | True |
| `gadma_container` | Image for GADMA (build from containers/Dockerfile.gadma). | `string` |  |  |  |
| `tools_container` | Image for plink/ADMIXTURE/TreeMix/minimap2/samtools (build from containers/Dockerfile.tools). | `string` |  |  |  |
| `wave_build` | Set by -profile wave. | `boolean` | False |  | True |
| `calling_container` | Image built from containers/Dockerfile.calling (GATK4, bwa-mem2, fastp, samtools, bamUtil, pysam). | `string` |  |  |  |
| `diyabc_container` | Image for DIYABC Random Forest (default: the prebuilt one). | `string` |  |  |  |
| `help_full` | Display the full detailed help message. | `boolean` |  |  |  |
| `show_hidden` | Display hidden parameters in the help message (only works when --help or --help_full are provided). | `boolean` |  |  |  |
| `version` | Display version and exit. | `boolean` |  |  | True |
| `validate_params` | Boolean whether to validate parameters against the schema at runtime | `boolean` | True |  | True |
| `monochrome_logs` | Do not use coloured log outputs. | `boolean` |  |  | True |
| `email` | Email address for completion summary. <details><summary>Help</summary><small>Set this parameter to your e-mail address to get a summary e-mail with details of the run sent to you when the workflow exits. If set in your user config file (`~/.nextflow/config`) then you don't need to specify this on the command line for every run.</small></details>| `string` |  |  |  |
| `email_on_fail` | Email address for completion summary, only when pipeline fails. <details><summary>Help</summary><small>An email address to send a summary email to when the pipeline is completed - ONLY sent if the pipeline does not exit successfully.</small></details>| `string` |  |  | True |
| `plaintext_email` | Send plain-text email instead of HTML. | `boolean` |  |  | True |
| `multiqc_config` | Custom config file to supply to MultiQC. | `string` |  |  | True |
| `multiqc_title` | MultiQC report title. Printed as page header, used for filename if not otherwise specified. | `string` |  |  |  |
| `multiqc_logo` | Custom logo file to supply to MultiQC. File name must also be set in the MultiQC config file | `string` |  |  | True |
| `max_multiqc_email_size` | File size limit when attaching MultiQC reports to summary emails. | `string` | 25.MB |  | True |
| `multiqc_methods_description` | Custom MultiQC yaml file containing HTML including a methods description. | `string` |  |  |  |

## VCF QC

Applied to the raw VCF before any analysis

| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `skip_qc` | Skip site/genotype/sample QC (input VCF already filtered). | `boolean` | False |  |  |
| `ploidy` | Organism ploidy. 'haploid' masks heterozygous calls and counts one chromosome per sample, even if genotypes are diploid-coded. (accepted: `auto`\|`haploid`\|`diploid`) | `string` | auto |  |  |
| `sample_ploidy` | Table of sample,ploidy (haploid/diploid, or 1/2; comma, tab or space separated) marking haploid samples among diploid ones, e.g. haploid cultures or male bees. Their heterozygous calls become missing and each counts as one chromosome. With --input, the samplesheet's ploidy column does the same (and the samples are also called as haploid). | `string` |  |  |  |
| `snp_gap` | Drop SNPs within this many bp of an indel. | `integer` | 5 |  |  |
| `min_qual` | Minimum site QUAL. | `number` | 30 |  |  |
| `gatk_hard_filters` | Apply GATK hard filters for annotations present in the header. | `boolean` | True |  |  |
| `scale_length_by_site_filters` | Absolute units with --input: also scale the callable length by the share of SNPs the QUAL/GATK hard filters keep. Those filters drop SNPs but no invariant sites; if the dropped SNPs were mostly real, unscaled sizes and split times are too small (dates too recent) by that share. Off by default because the filters also remove false SNPs; the report states the share either way. | `boolean` | False |  |  |
| `max_depth_factor` | Drop sites with INFO/DP greater than this multiple of the median. | `number` | 2.0 |  |  |
| `min_gt_depth` | Set genotypes with FORMAT/DP below this to missing. Keep it at about min_gq/3 + 1 or more for diploid calls: with fewer reads a homozygote cannot reach the GQ threshold while a heterozygote can, so low-depth genotypes that survive are almost all heterozygous and heterozygosity is inflated in low-coverage samples (11-30% at 10x with a floor of 4 in the test data; 0-7% with 8). | `integer` | 8 |  |  |
| `min_gq` | Set genotypes with FORMAT/GQ below this to missing. | `integer` | 20 |  |  |
| `max_sample_missing` | Remove samples with a higher fraction of missing genotypes. | `number` | 0.5 |  |  |
| `clone_correct` | Collapse clonal samples (repeated multilocus genotypes) to one representative. | `boolean` | True |  |  |
| `relatedness_threshold` | Flag sample pairs within a population whose relatedness reaches this value (0.5 = full siblings, or parent and offspring; 0.25 = half-sibs; 1 = clones). Works for haploid, diploid and mixed samples; populations with fewer than 4 samples are not assessed. 0 = off. | `number` | 0.35 |  |  |
| `remove_relatives` | Keep one sample (the one with the least missing data) of each group of related samples (--relatedness_threshold). Default: report only. | `boolean` | False |  |  |
| `clone_threshold` | Maximum pairwise distance treated as clonal. | `number` | 0.005 |  |  |
| `min_samples_per_pop` | Warn when a population retains fewer samples. | `integer` | 4 |  |  |
| `qc_max_sites` | Random SNP subset used for distances and PCA. | `integer` | 20000 |  |  |
| `sample_years` | Table with sample and year columns (CSV or TSV; unknown years as N/A). Enables the old-specimen sensitivity analysis and --exclude_before. | `string` |  |  |  |
| `old_sample_year` | Specimens collected before this year are 'old' in the sensitivity analysis. | `integer` | 1950 |  |  |
| `exclude_before` | Remove ingroup specimens collected before this year (for a full rerun without them). Unknown years are kept. | `integer` |  |  |  |
| `pilot` | Pilot run: first population set, its given topology, the most demanding of the models the full run would fit, at the real GADMA settings. Reports runtime, repeat and Godambe convergence, and the projected cost of the full run. Skips origin, structure and sensitivity steps. | `boolean` |  |  |  |
| `skip_clonality` | Skip the multilocus linkage disequilibrium (r̄d) test per population. | `boolean` | False |  |  |
| `clonality_max_missing` | Loci missing in more than this fraction of a population's samples are not used for r̄d. | `number` | 0.2 |  |  |
| `clonality_permutations` | Permutations for the r̄d test (smallest p-value = 1/(n+1)). | `integer` | 199 |  |  |
| `clonality_block_bp` | Loci further apart than this on a contig, or on different contigs, count as unlinked for the between-block r̄d. | `integer` | 100000 |  |  |
| `ab_min_depth` | Allele-balance QC: only heterozygous calls with at least this many allele reads are used. | `integer` | 10 |  |  |
| `ab_max_excess` | Allele-balance QC: a sample is flagged as mixed/contaminated when its excess of lopsided heterozygotes (minor allele < 30% of reads, beyond the binomial expectation) per callable bp is a robust outlier in the cohort and its lopsided share exceeds the expectation by at least this much. | `number` | 0.05 |  |  |
| `skip_genotype_qc` | Skip the genotype QC: allele balance (mixed or contaminated samples), reference bias, and diversity per callable bp. | `boolean` | False |  |  |
| `exclude_mixed` | Leave samples flagged as mixed or contaminated (allele-balance check) out of every analysis of this run. Default: report them only. | `boolean` | False |  |  |
| `max_sample_missing_old` | Missingness cap for specimens collected before --old_sample_year (needs collection years: --sample_years or the samplesheet's year column). Unset: --max_sample_missing applies to every sample. A sample with almost no calls (missing near 1) contributes nothing at any cap. | `number` |  |  |  |

## Population structure



| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `skip_structure` | Skip f-statistics, ADMIXTURE, TreeMix and the introductions analysis. | `boolean` | False |  |  |
| `admixture_kmax` | Largest K for ADMIXTURE (runs K=1..kmax). | `integer` | 6 |  |  |
| `admixture_cv` | ADMIXTURE cross-validation folds. | `integer` | 10 |  |  |
| `treemix_max_m` | TreeMix migration edges tested (0..max). | `integer` | 3 |  |  |
| `treemix_k` | SNPs per TreeMix block (accounts for linkage; used for SEs). | `integer` | 500 |  |  |
| `skip_introductions` | Skip the introductions analysis: the sample tree (neighbour joining on allele-sharing distance, rooted on the outgroup, block bootstrap) that counts separate lineages per region, and the per-sample source assignment by outgroup f3 / f4. | `boolean` | False |  |  |
| `introductions_bootstrap` | Block-bootstrap trees for the introductions analysis (clade support and the share of trees splitting each region); 0 = point tree only. | `integer` | 100 |  |  |
| `lineage_dating` | When a region holds more than one lineage on the sample tree (moderate or strong evidence), date each lineage (introduction) with a two-population GADMA fit against its source population. | `boolean` | True |  |  |
| `lineage_min_samples` | Smallest lineage (samples) given a GADMA fit to date it; smaller lineages get only their oldest collection year. | `integer` | 3 |  |  |
| `lineage_structure` | GADMA final structure of the two-population lineage fits (periods before, after the split). 1,2 allows a founding size after the split, so a bottleneck is not read as time. | `string` | 1,2 |  |  |

## Haplotype checks

Recent crashes and founding events, read from long identical stretches of genome within and between specimens. No demographic model is used, so they check whichever is fitted.

| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `skip_haplotype_checks` | Skip the haplotype checks. | `boolean` | False |  |  |
| `recombination_rate` | Recombination rate in cM per Mb: turns the ages of the crashes into generations. <details><summary>Help</summary><small>Without it only relative ages are given (this population's crash against that one's) and an upper limit from the mutation rate: ten times less recombination makes the same stretches about ten times older.</small></details>| `number` |  |  |  |
| `haplotype_length` | Length in bp from which an identical stretch counts as long (default: read from the data, 20 kb or more). <details><summary>Help</summary><small>By default the shortest length on a fixed ladder (20 kb to 10 Mb) at which such stretches fill at most a tenth of the genome in the most diverse population. Set it to compare runs that chose different lengths.</small></details>| `integer` |  |  |  |

## GADMA run control

Checkpointing, retries, stopping rules and cluster submission for long GADMA fits.

| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `gadma_checkpoint_dir` | Directory on a local or shared filesystem for GADMA checkpoints (default <outdir>/gadma_checkpoints; 'none' disables). A killed or timed-out fit resumes from here on retry or with -resume. | `string` |  |  |  |
| `gadma_checkpoint_minutes` | Minutes between checkpoint copies. | `integer` | 15 |  |  |
| `gadma_max_retries` | Retries of a GADMA task after a kill or time limit; each resumes from its checkpoint. | `integer` | 3 |  |  |
| `gadma_stuck_generations` | GADMA 'Stuck generation number': a genetic-algorithm stage stops after this many generations without improvement (GADMA default 100). The pilot report suggests a value. Default 200 (GADMA's own default is 100): longer runs, so the repeats are more likely to agree. | `integer` | 200 |  |  |
| `gadma_global_maxiter` | GADMA 'Global maxiter': cap on genetic-algorithm generations per structure stage. | `integer` |  |  |  |
| `gadma_local_maxiter` | GADMA 'Local maxiter': cap on local-optimisation iterations. | `integer` |  |  |  |
| `slurm_queue` | SLURM partition (-profile slurm). | `string` |  |  |  |
| `slurm_options` | Extra sbatch options for every job, e.g. '--account=mylab --qos=long' (-profile slurm). | `string` |  |  |  |
| `slurm_queue_size` | Maximum jobs queued at once (-profile slurm). | `integer` | 50 |  |  |
| `gadma_keep_finished` | Keep each finished GADMA fit in the checkpoint directory, keyed by its inputs and GADMA version; a task re-run with identical inputs (e.g. after changing the CPU limit or cleaning the work directory) reuses it instead of fitting again. | `boolean` | True |  |  |
| `slurm_queues` | Tiered SLURM settings only (-profile slurm_tiered): your short, long and unlimited partitions, comma-separated. <details><summary>Help</summary><small>Most jobs go to the first, GADMA fits to the second, and anything killed for time or memory moves up a tier. -profile clark sets Clark University's.</small></details>| `string` |  |  |  |
| `slurm_hours` | Tiered SLURM settings only: the hours each tier may run, comma-separated (e.g. '23,143,1440'), just under each partition's limit. | `string` |  |  |  |

## Variant calling (--input)

Read trimming, mapping and GATK4 joint genotyping when starting from reads or BAMs. Hard filters are applied afterwards by the VCF QC (--gatk_hard_filters).

| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `cohort_name` | File name (without extension) of the jointly genotyped VCF on the reads route. | `string` | cohort |  |  |
| `min_read_length` | fastp: drop reads shorter than this after trimming (modern samples). | `integer` | 36 |  |  |
| `historical_min_read_length` | fastp: minimum read/merged-fragment length for historical samples. | `integer` | 30 |  |  |
| `fastp_extra_args` | Extra fastp options for every sequencing unit. | `string` |  |  |  |
| `damage_mask_bp` | Read-end bases masked before calling: unset = each sample's measured damage tail (auto); a number = that many bases for historical samples (0 = off) | `integer` |  |  |  |
| `damage_mask_threshold` | auto mask: mask read positions whose excess C→T (5′) / G→A (3′) over the interior rate is at least this. | `number` | 0.01 |  |  |
| `damage_mask_max` | auto mask: never mask more than this many bases per read end. | `integer` | 10 |  |  |
| `hc_min_base_quality` | HaplotypeCaller --min-base-quality-score. | `integer` | 20 |  |  |
| `hc_min_mapq` | HaplotypeCaller --minimum-mapping-quality. | `integer` | 20 |  |  |
| `hc_extra_args` | Extra HaplotypeCaller options. | `string` |  |  |  |
| `genotype_extra_args` | Extra GenotypeGVCFs options. | `string` |  |  |  |
| `min_mapping_rate` | Flag samples with a lower fraction of reads mapped. | `number` | 0.5 |  |  |
| `min_mean_depth` | Flag samples below this mean non-duplicate depth. | `number` | 5 |  |  |
| `save_gvcf` | Publish per-sample GVCFs (to add samples later without recalling the others). | `boolean` | True |  |  |
| `save_alignments` | Publish duplicate-marked BAMs. | `boolean` | False |  |  |
| `damage_mask_mode` | Within each sample's damage tail: 'aware' gives quality 0 only to bases that could be deamination (T on reference C toward the 5' end, A on G toward the 3' end of merged reads): fewest bases, but in principle a small pull toward the reference at transition hets, which the genotype QC measures; 'symmetric' masks every read at reference C/T (5') and G/A (3') positions, so both alleles lose the same evidence (about half the tail; costs heterozygote recall); 'all' masks every tail base. (accepted: `aware`\|`symmetric`\|`all`) | `string` | aware |  |  |
| `optical_duplicate_distance` | MarkDuplicates OPTICAL_DUPLICATE_PIXEL_DISTANCE: 100 for unpatterned flowcells, 2500 for patterned ones (NovaSeq, HiSeq X/4000). It only decides whether a duplicate is counted as optical or PCR in the metrics (and the library-size estimate); every duplicate is flagged either way. | `integer` | 100 |  |  |

## Institutional config options

Parameters used to describe centralised config profiles. These should not be edited.

| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `custom_config_version` | Git commit id for Institutional configs. | `string` | master |  | True |
| `custom_config_base` | Base directory for Institutional configs. <details><summary>Help</summary><small>If you're running offline, Nextflow will not be able to fetch the institutional config files from the internet. Set NXF_OFFLINE=true, or download the configs and point this parameter at their location.</small></details>| `string` | https://raw.githubusercontent.com/nf-core/configs/master |  | True |
| `config_profile_name` | Institutional config name. | `string` |  |  | True |
| `config_profile_description` | Institutional config description. | `string` |  |  | True |
| `config_profile_contact` | Institutional config contact information. | `string` |  |  | True |
| `config_profile_url` | Institutional config URL link. | `string` |  |  | True |
