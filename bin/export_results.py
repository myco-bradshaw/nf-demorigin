#!/usr/bin/env python3
"""
export_results.py — final outputs for demorigin:

  demorigin_results.xlsx   every reported statistic, one sheet per table, with a
                           README sheet describing each sheet and its columns
  software_versions.yml    nf-core style: process -> {tool: version}, plus Workflow
  software_versions.tsv    one row per tool/version with the processes that used it
  software_methods.md      methods paragraph + references for the tools used

All inputs are optional; sheets are written only for tables that exist.
"""
import argparse
import csv
import glob
import json
import os
import platform
import re
import sys
from collections import OrderedDict, defaultdict

from demorigin_version import VERSION  # noqa: E402,F401  (single source of the version)

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
import gadma_ci as gci  # noqa: E402  (CI loading incl. refits)

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))

CITATIONS = {
    "nextflow": "Di Tommaso P. et al. (2017) Nextflow enables reproducible computational workflows. Nat Biotechnol 35:316–319.",
    "bcftools": "Danecek P. et al. (2021) Twelve years of SAMtools and BCFtools. GigaScience 10:giab008.",
    "gadma": "Noskova E. et al. (2023) GADMA2: more efficient and flexible demographic inference from genetic data. GigaScience 12:giad059; Noskova E. et al. (2020) GigaScience 9:giaa005.",
    "moments": "Jouganous J. et al. (2017) Inferring the joint demographic history of multiple populations: beyond the diffusion approximation. Genetics 206:1549–1567.",
    "dadi": "Gutenkunst R.N. et al. (2009) Inferring the joint demographic history of multiple populations from multidimensional SNP frequency data. PLoS Genet 5:e1000695.",
    "demes": "Gower G. et al. (2022) Demes: a standard format for demographic models. Genetics 222:iyac131.",
    "msprime": "Baumdicker F. et al. (2022) Efficient ancestry and mutation simulation with msprime 1.0. Genetics 220:iyab229.",
    "numpy": "Harris C.R. et al. (2020) Array programming with NumPy. Nature 585:357–362.",
    "scipy": "Virtanen P. et al. (2020) SciPy 1.0. Nat Methods 17:261–272.",
    "matplotlib": "Hunter J.D. (2007) Matplotlib: a 2D graphics environment. Comput Sci Eng 9:90–95.",
    "psi": "Peter B.M. & Slatkin M. (2013) Detecting range expansions from genetic data. Evolution 67:3274–3289.",
    "cline": "Ramachandran S. et al. (2005) Support from the relationship of genetic and geographic distance in human populations for a serial founder effect originating in Africa. PNAS 102:15942–15947.",
    "godambe": "Coffman A.J., Hsieh P.H., Gravel S. & Gutenkunst R.N. (2016) Computationally efficient composite likelihood statistics for demographic inference. Mol Biol Evol 33:591–593.",
    "build": "Aho A.V., Sagiv Y., Szymanski T.G. & Ullman J.D. (1981) Inferring a tree from lowest common ancestors with an application to the optimization of relational expressions. SIAM J Comput 10:405–421.",
    "rbard": "Agapow P.-M. & Burt A. (2001) Indices of multilocus linkage disequilibrium. Mol Ecol Notes 1:101–102.",
    "king": "Manichaikul A. et al. (2010) Robust relationship inference in genome-wide association studies. Bioinformatics 26:2867–2873.",
    "gatk4": "Poplin R. et al. (2018) Scaling accurate genetic variant discovery to tens of thousands of samples. bioRxiv 201178; Van der Auwera G.A. & O'Connor B.D. (2020) Genomics in the Cloud. O'Reilly.",
    "bwa-mem2": "Vasimuddin Md., Misra S., Li H. & Aluru S. (2019) Efficient architecture-aware acceleration of BWA-MEM for multicore systems. IEEE IPDPS 2019:314–324.",
    "fastp": "Chen S., Zhou Y., Chen Y. & Gu J. (2018) fastp: an ultra-fast all-in-one FASTQ preprocessor. Bioinformatics 34:i884–i890.",
    "samtools": "Danecek P. et al. (2021) Twelve years of SAMtools and BCFtools. GigaScience 10:giab008.",
    "bamutil": "Jun G., Wing M.K., Abecasis G.R. & Kang H.M. (2015) An efficient and scalable analysis framework for variant extraction and refinement from population-scale DNA sequence data. Genome Res 25:918–925.",
    "nj": "Saitou N. & Nei M. (1987) The neighbor-joining method: a new method for reconstructing phylogenetic trees. Mol Biol Evol 4:406–425.",
    "fstats": "Patterson N. et al. (2012) Ancient admixture in human history. Genetics 192:1065–1093.",
    "dxy": "Nei M. & Li W.-H. (1979) Mathematical model for studying genetic variation in terms of restriction endonucleases. PNAS 76:5269–5273.",
    "hudson_fst": "Hudson R.R., Slatkin M. & Maddison W.P. (1992) Estimation of levels of gene flow from DNA sequence data. Genetics 132:583–589.",
    "tempest": "Rambaut A., Lam T.T., Max Carvalho L. & Pybus O.G. (2016) Exploring the temporal structure of heterochronous sequences using TempEst (formerly Path-O-Gen). Virus Evol 2:vew007.",
    "diyabc": "Collin F.-D. et al. (2021) Extending approximate Bayesian computation with supervised machine learning to infer demographic history from genetic polymorphisms using DIYABC Random Forest. Mol Ecol Resour 21:2598–2613.",
    "abcrf": "Pudlo P. et al. (2016) Reliable ABC model choice via random forests. Bioinformatics 32:859–866.",
    "roh": "McQuillan R. et al. (2008) Runs of homozygosity in European populations. Am J Hum Genet 83:359–372.",
    "ibd_length": "Palamara P.F., Lencz T., Darvasi A. & Pe'er I. (2012) Length distributions of identity by descent reveal fine-scale demographic history. Am J Hum Genet 91:809–822.",
    "tajima": "Tajima F. (1989) Statistical method for testing the neutral mutation hypothesis by DNA polymorphism. Genetics 123:585–595.",
}

# sheet name -> (description, {column: meaning})
SHEET_DOCS = {
    "Summary": ("Conclusions from the HTML report, grouped: answers to the study questions, caveats that change how "
                "to read them, and data notes.", {"answer_has_caveat": "an answer that carries its own warning (shown with ⚠)"}),
    "Run_info": ("Pipeline version, Nextflow version, run name, command line and every parameter value.", {}),
    "QC_site_filters": ("Sites remaining after each site/genotype filtering step.",
                        {"step": "filter step", "sites_remaining": "sites left after the step",
                         "description": "rule applied"}),
    "Read_mapping": ("Variant-calling route (--input): per-sample trimming, mapping, duplication, depth and DNA damage "
                     "before calling.",
                     {"mapping_rate": "fraction of reads aligned to the reference",
                      "duplicate_rate": "fraction of mapped reads flagged as PCR/optical duplicates",
                      "mean_depth": "mean depth of non-duplicate aligned bases over the reference",
                      "fragment_length_median": "median length of merged / single-end reads (molecule length)",
                      "ct1": "C→T mismatch frequency at the first 5' base",
                      "ct_interior": "C→T frequency 10–25 bases in (background)",
                      "ct1_excess": "ct1 − ct_interior: damage signal (old DNA: typically > 0.01)",
                      "ga1": "G→A at the last 3' base (merged/single-end reads)",
                      "merged_dups_5prime_only": "merged-fragment duplicates as MarkDuplicates marks them (5' end only)",
                      "merged_dups_both_ends": "merged-fragment duplicates by both molecule ends (used)",
                      "flags": "low_mapping, low_depth, weak_damage_for_historical, damage_in_modern_sample"}),
    "Callable_sites": ("Callable bp from the per-sample GVCFs under the VCF QC's depth/GQ/call-rate rules: jointly "
                       "(all ingroup populations; the genome-wide callable length for absolute units), per population "
                       "and per sample.", {}),
    "Genotype_QC_samples": ("Allele-balance and reference-bias QC per sample.",
                            {"skewed_het_share": "hets whose minor allele carries < 30% of reads",
                             "skewed_het_expected": "the same share expected for a single diploid (binomial at each het's depth)",
                             "skewed_het_excess": "observed − expected; above --ab_max_excess = mixed/contaminated",
                             "ref_fraction_at_hets": "mean reference-allele share of reads at hets (0.5 = no reference bias)",
                             "divergence_from_reference": "alt alleles per callable bp (or per called SNP without callable sites)",
                             "het_per_callable_bp": "heterozygous calls per callable bp",
                             "ploidy": "alleles per called genotype (haploid samples have no hets: allele-balance checks do not apply)"}),
    "Genotype_QC_populations": ("Per-population means of the genotype QC, and nucleotide diversity per callable bp "
                                "(counts invariant sites; comparable across populations with different coverage).", {}),
    "QC_samples": ("Per-sample QC from the site-filtered VCF.",
                   {"status": "keep / removed", "reason": "why a sample was removed",
                    "missing_frac": "fraction of sites with a missing genotype",
                    "het_rate": "heterozygous calls / called sites",
                    "ploidy": "alleles per called genotype (1 = haploid sample, e.g. --sample_ploidy or the samplesheet ploidy column)",
                    "clone_group": "multilocus-genotype group (clone correction)",
                    "nearest_population": "population with the smallest mean genetic distance"}),
    "QC_clone_groups": ("Samples collapsed as clones; one representative kept per group.", {}),
    "QC_relatedness": ("Pairwise relatedness within populations (after clone correction).",
                       {"relatedness": "0 unrelated, ~0.5 siblings / parent-offspring, 1 clones; "
                                       "from `method`",
                        "method": "KING-robust (two diploids) or allele sharing (a pair with a haploid sample)",
                        "relatedness_allele_sharing": "1 - mismatch / its expectation for unrelated samples on the "
                                                      "same sites and genotype classes, calibrated by the median pair",
                        "relatedness_king": "2 x KING-robust within-family kinship (diploid pairs)",
                        "related": "relatedness >= --relatedness_threshold"}),
    "QC_PCA": ("PCA coordinates of retained ingroup samples.", {}),
    "Population_stats": ("Diversity and bottleneck statistics per population.",
                         {"He_snp_mean": "mean expected heterozygosity at SNP sites",
                          "proj_n": "chromosomes the SFS was projected to for π, θW and D",
                          "pi_per_snp": "nucleotide diversity per SNP site (projected)",
                          "thetaW_per_snp": "Watterson's θ per SNP site (projected)",
                          "tajimas_D": "Tajima's D (higher = loss of rare variants, e.g. recent bottleneck)",
                          "in_cline": "used in the diversity-cline origin search"}),
    "Psi_pairs": ("Directionality index ψ for every population pair (Peter & Slatkin 2013).",
                  {"psi": "ψ(i,j) > 0: derived alleles more frequent in i, so i is farther from the source",
                   "se_boot": "block-bootstrap standard error", "z": "ψ / SE",
                   "dist_km": "great-circle distance between population centroids",
                   "in_tdoa": "pair used in the TDOA origin search"}),
    "Psi_specimen_pairs": ("ψ for every specimen pair within origin_pops.", {}),
    "Psi_specimen_points": ("Specimens used in per-specimen ψ, with mean signed ψ (lower = nearer origin).", {}),
    "Origin_estimates": ("Origin point from each line of evidence, with bootstrap 95% CI where available.", {}),
    "Temporal_signal": ("Molecular clock from the specimens' collection years (TEMPORAL_SIGNAL): slope of the "
                        "derived-allele share (transversions) on year, its block-bootstrap 95% CI, date-randomisation "
                        "p values, the rate per site per year (or its upper bound) and whether the ends of the "
                        "mutation rate / generation time range are ruled out.", {}),
    "Population_refinement": ("Population changes of this run's population models (--refine_populations, from "
                              "scripts/refine_populations.py) and related samples removed by the QC.",
                              {"new_population": "population in GADMA, psi/TDOA and the cline (empty = left out)",
                               "action": "unchanged / relabelled / excluded / removed by QC"}),
    "Tree_check": ("Which rooted tree each set of three populations supports, read from its joint spectrum before any fit "
                   "(tree_check.py). The closest pair has the smallest difference and the most shared derived alleles; "
                   "the third population splits off first.",
                   {"difference": "mean pairwise difference between the two populations per SNP (dXY)",
                    "fst": "Hudson's Fst (ratio of averages)",
                    "shared_derived": "mean product of the derived-allele frequencies (outgroup f3 on the ancestral "
                                      "allele); empty for a folded spectrum",
                    "support_difference": "share of block-bootstrap spectra in which this pair differs least",
                    "support_shared": "share of block-bootstrap spectra in which this pair shares most",
                    "status": "clear: both statistics agree in at least --tree_min_support of the bootstraps"}),
    "DIYABC_claims": ("DIYABC Random Forest: votes for each claim (by default, which region branched off first) in every run.",
                      {"votes_pct": "share of the forest's trees choosing the claim",
                       "probability": "probability that the winning claim is right (a second forest trained on the first one's errors)",
                       "recognised_pct": "how often simulations of this claim are recognised as such",
                       "as_low_if_true_pct": "share of this claim's own simulations that got as few votes as the data gives it; "
                                             "below 1 in every run rules the claim out"}),
    "DIYABC_histories": ("DIYABC Random Forest: votes for every single history.", {}),
    "DIYABC_origin": ("DIYABC Random Forest, --diyabc_test_origin: votes for each origin in every run. Columns as in DIYABC_claims.", {}),
    "DIYABC_origin_histories": ("DIYABC Random Forest, --diyabc_test_origin: votes for every single history.", {}),
    "DIYABC_origin_runs": ("DIYABC Random Forest, --diyabc_test_origin: its runs. Columns as in DIYABC_runs.", {}),
    "DIYABC_runs": ("DIYABC Random Forest runs: which specimens and SNPs, and whether the simulations can reproduce the data.",
                    {"statistics_outside_pct": "summary statistics of the data outside the central 99% of the simulated values (limit 10)",
                     "simulations_as_unusual_pct": "simulations of the winning claim lying as far from the centre as the data (limit 1)"}),
    "Haplotype_specimens": ("Long identical stretches within each diploid specimen (its two genome copies agree).",
                            {"het_pct": "heterozygous share of the called SNPs",
                             "longest_kb": "longest identical stretch; pct_gt...kb: share of the genome in identical stretches longer than that",
                             "founder_share": "share of the genome descending from the crash (fitted)",
                             "decay_per_kb": "how fast stretches become rarer with length: 2 x generations x (recombination + mutation rate) "
                                             "per kb; larger = older crash",
                             "flag": "mixed: far more heterozygous than its population; inbred: far longer stretches"}),
    "Haplotype_pop_pairs": ("Share of the genome that specimens of two populations have in common in long stretches (median of pairs).",
                            {"background": "what both share with the baseline (most diverse) population anyway; subtracted before the comparison",
                             "between_vs_within": "crash stretches shared between the two populations / within them: near 1 = one crash, "
                                                  "then spread; near 0 = separate crashes"}),
    "Haplotype_specimen_pairs": ("The same for every pair of specimens, most similar first.", {}),
    "Haplotype_linkage": ("Mean r² between SNPs by distance, per population with at least 4 diploid specimens.",
                          {"half_distance_bp": "distance at which linkage above the unlinked level has halved"}),
    "Topology_ranking": ("Every GADMA fit (topology x model) ranked within its population set by CLAIC (or, when not every "
                         "fit converged, by AIC or log-likelihood: see criterion). "
                         "status: NOT INTERPRETED until the repeats agree (--min_repeats_agree) and the fit is at an "
                         "optimum.",
                         {"ancestral_lineage": "first GADMA label = first-diverging lineage",
                          "claic": "shown only where valid (converged fit, positive Godambe penalty)",
                          "n_parameters": "parameters of the model; n_parameters_estimable: those not at a constraint",
                          "model_shape": "size dynamics of each deme's epochs and the migration rates: why fits of one "
                                         "structure have different parameter counts",
                          "repeats_agree": "enough GADMA repeats reach the best log-likelihood",
                          "loglik_recomputed": "log-likelihood of the best model recomputed with moments",
                          "model_chosen_by": "which of GADMA's best models is reported (--model_criterion)",
                          "delta_loglik": "difference from the best topology in the set"}),
    "Model_tests": ("Structured comparisons on the best topology: alternative structures / migration settings "
                    "(delta = score of alternative minus best; > 10 strong, 4-10 moderate, < 4 not distinguishable), "
                    "the preferred topology under each model, and founder events (founding size / source size).",
                    {"support_for_best": "unresolved while the set's fits have not converged",
                     "present_vs_source": "founder rows: present size / source size (founding size x growth)",
                     "at_bound": "founder rows: the founding size sits at GADMA's size bound"}),
    "GADMA_demes": ("Every deme (population) in each best GADMA model: times, sizes and size dynamics.",
                    {"start_time": "time the deme appears (model time units, back from present)",
                     "end_time": "time the deme ends (0 = extant)",
                     "size_at_start": "size at the start of its first epoch", "size_at_end": "size at present / end"}),
    "GADMA_epochs": ("Every epoch of every deme in each best GADMA model.", {}),
    "GADMA_splits": ("Split events in each best GADMA model, oldest first.", {}),
    "GADMA_migration": ("Continuous migration rates and pulses in each best GADMA model.", {}),
    "Ancestral_alleles": ("Polarisation from outgroup genome(s): SNPs called per outgroup and the consensus.",
                          {"called_frac": "fraction of ingroup SNPs with a confident outgroup base",
                           "third_allele": "outgroup base matches neither REF nor ALT (left unpolarised)"}),
    "Sensitivity_populations": ("Diversity and Tajima's D with all specimens vs only those collected after "
                                "--old_sample_year (same projected sample size in both), with paired "
                                "block-bootstrap SEs; |z| >= 2 is flagged.", {}),
    "Sensitivity_psi": ("ψ with and without old specimens; 'change' flags direction or significance changes.", {}),
    "Sensitivity_samples": ("Per specimen: collection year and the C>T/G>A fraction of its private singletons "
                            "(DNA-damage proxy; compare with the modern median).", {}),
    "Sensitivity_specimens": ("Per-specimen ψ on all SNPs vs transversions only. Damage at shared sites pulls old "
                              "specimens toward the source; |shift z| > 3 vs modern specimens is flagged.", {}),
    "GADMA_runs": ("One row per GADMA fit: time-unit mode, fraction of VCF SNPs kept in its SFS, the effective "
                   "sequence length used, and wall-clock runtime.",
                   {"units_mode": "absolute (mu + callable_length), relative (no mu; comparable across sets) or fixed "
                                  "(one --sequence_length; not comparable)",
                    "effective_sequence_length": "callable length x sfs_site_fraction passed to GADMA"}),
    "Goodness_of_fit": ("How well each set's best model reproduces the SFS: Anscombe residuals (good: <= 1% of cells "
                        "beyond +-3; poor: > 5%) and observed/expected singletons per population; residuals by "
                        "region of the spectrum and the polarization check.",
                        {"misfit_pattern": "region where the model misses most, and its usual cause",
                         "<region>_mean_residual": "> 0: more SNPs observed than the model expects",
                         "p_misid_fitted": "share of misassigned ancestral alleles fitted by GADMA with the demography",
                         "p_misid_post_hoc": "share of misassigned ancestral alleles estimated after the fit, demography "
                                             "held at its values (on top of p_misid_fitted, when there is one)",
                         "polarization_signal": "strong: folding removes most of the misfit, or a sizeable share "
                                                "improves the fit clearly"}),
    "Repeat_parameters": ("Among GADMA repeats that reach the best likelihood: each reported quantity per repeat and "
                          "its fold range (max/min). > 1.25 for a time or size = likelihood ridge.", {}),
    "Introductions": ("Separate lineages per region on the sample tree (neighbour joining on allele-sharing distance, "
                      "rooted on the outgroup, block bootstrap), on all SNPs and on transversions only.",
                      {"clades": "maximal clades holding only this region's samples on the point tree",
                       "p_clades_ge2": "share of bootstrap trees splitting the region into ≥ 2 clades",
                       "split_support": "bootstrap support of the best-supported clade joining some, not all, of the "
                                        "region's samples with other samples (the evidence for > 1 lineage)",
                       "split_clade": "that clade's samples",
                       "evidence": "strong (≥ 0.95) / moderate (≥ 0.70) evidence for more than one lineage, else "
                                   "consistent with one"}),
    "Lineages": ("Lineages (<region>_L1, ...) of regions holding more than one: samples, source population "
                 "(outgroup f3 votes), whether a GADMA fit dates it, and the oldest collection year.", {}),
    "Lineage_dates": ("Each lineage's split from its source from a two-population GADMA fit (the introduction, or "
                      "earlier if the true source was not sampled), dated like Split_timeline, with the oldest "
                      "collection year of its specimens as a bound.",
                      {"check": "agreement of the fitted date with the oldest specimen (it cannot have arrived later)"}),
    "Introduction_clades": ("Each region's clades on the point sample tree, with bootstrap support.", {}),
    "Sample_sources": ("Closest region of each sample by outgroup f3 (shared drift since the outgroup split; the "
                       "sample's own region without it), with f4 z-scores by delete-one-block jackknife.",
                       {"closest_other_region": "region other than its own sharing most drift with the sample",
                        "z_vs_next": "f4 z of the closest against the next closest other region",
                        "z_other_vs_own": "f4 z of the closest other region against its own region",
                        "closer_to_other_region": "True when z_other_vs_own > 3"}),
    "Clonality_rbard": ("Multilocus linkage disequilibrium per population (standardised index of association r̄d), "
                        "over all loci and between contigs (immune to physical linkage), with permutation p-values "
                        "and jackknife CIs. Flag: r̄d between contigs > 0.05 and p <= 0.01.",
                        {"rbard_unlinked": "r̄d over pairs of loci on different contigs",
                         "IA": "index of association (depends on the number of loci)"}),
    "GADMA_CI_refit": ("Fallback CIs for each set's best model when Godambe failed at GADMA's optimum: status, "
                       "reason, re-optimised log-likelihood and the method that produced the intervals.", {}),
    "Trio_consistency": ("Do the best topologies of the population sets fit into one rooted tree? Rooted triplets "
                         "from each set, whether each conflicts, and the supertree when they are compatible.", {}),
    "Trio_time_order": ("Pairs from different sets whose divergence times should be ordered by the combined tree "
                        "(a pair inside a smaller clade must split more recently).", {}),
    "Pilot_summary": ("Pilot run (--pilot): runtime, repeat convergence and Godambe convergence of one fit at real "
                      "settings, used to plan the full run.", {}),
    "Split_timeline": ("Divergence time of every population pair in the best fit of each set, with Godambe CI where "
                       "available. Rows for the same pair from different sets are on one time scale unless "
                       "units_mode is 'fixed'.", {}),
    "Split_timeline_checks": ("Pairs fitted in more than one population set: do their divergence times agree?", {}),
    "Museum_bias": ("Parametric bootstrap of each set's best model with the real collection years: how much treating "
                    "museum specimens as contemporary moves each split time.",
                    {"ratio_median": "refit / true split time with the real collection times (median of replicates)",
                     "control_ratio_median": "the same with every sample at time 0 (refit and small-sample bias)",
                     "museum_bias": "ratio_median / control_ratio_median: > 1, the split looks older than it is; < 1, younger",
                     "split_time_corrected": "fitted split time / museum_bias (generations before the latest collection)"}),
    "GADMA_repeats": ("Log-likelihood of every independent GADMA repeat. If few repeats reach the best value, "
                      "the optimum is not reproducible.", {}),
    "GADMA_parameter_CI": ("95% confidence intervals for each run's best model: Godambe (block-bootstrap spectra) at "
                           "GADMA's optimum, or for a set's best model the fallback (ci_method) when that failed.",
                           {"value": "GADMA's point estimate (model units; ancestral size fixed as reference)",
                            "value_reoptimised": "fallback only: the re-optimised estimate the interval is centred on",
                            "ci_method": "Godambe | Godambe (re-optimised) | bootstrap refit (B=n) | none",
                            "at_refit_bound": "bootstrap refits piled up at the search bound: interval open on that side",
                            "ci_fold_width": "upper/lower CI ratio; > 10 = poorly constrained"}),
    "ADMIXTURE_CV": ("ADMIXTURE cross-validation error per K (lowest = best supported K).", {}),
    "ADMIXTURE_Q": ("ADMIXTURE ancestry proportions per sample for every K.", {}),
    "F3_admixture": ("f3(target; source_1, source_2). z < -3: target is admixed.", {}),
    "F3_outgroup": ("Outgroup f3(Out; pop_1, pop_2): shared drift.", {}),
    "F4_D": ("f4(W,X;Y,Z) and Patterson's D with block-jackknife SE. |z| > 3: not tree-like.",
             {"reading": "with W = outgroup: which of Y/Z shares more drift with X"}),
    "TreeMix_models": ("TreeMix log-likelihood and variance explained for each number of migration edges m.", {}),
    "TreeMix_migrations": ("Migration edges inferred by TreeMix (weight, jackknife SE and p-value).", {}),
    "Software_versions": ("Every tool and library version used, and the processes that used it.", {}),
    "References": ("Citations for the methods and software.", {}),
}


# --------------------------------------------------------------------------- #
def parse_versions_yml(path):
    """Tiny parser for nf-core versions.yml ("PROC":\\n    tool: version)."""
    out = defaultdict(dict)
    proc = None
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            m = re.match(r'^"?([^"\s][^"]*?)"?:\s*$', line.rstrip())
            if m and not line.startswith(" "):
                proc = m.group(1)
                continue
            m = re.match(r"^\s+([^:]+):\s*(.*)$", line.rstrip())
            if m and proc:
                out[proc][m.group(1).strip()] = m.group(2).strip().strip("\"'")
    return out


def read_tsv(path, delim="\t"):
    if not path or not os.path.exists(path) or os.path.getsize(path) == 0:
        return []
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter=delim))


def num(v):
    if v is None:
        return None
    if isinstance(v, (int, float)):
        return v
    s = str(v).strip()
    if s in ("", "NA", "nan", "None"):
        return None if s != "nan" else None
    try:
        return int(s) if re.fullmatch(r"-?\d+", s) else float(s)
    except ValueError:
        return s


def find(dirs, pattern):
    for d in dirs:
        if not d:
            continue
        hits = sorted(glob.glob(os.path.join(d, "**", pattern), recursive=True))
        if hits:
            return hits[0]
    return None


# --------------------------------------------------------------------------- #
def _routes_text(source, regions, origin):
    """What DIYABC's built-in histories compare, for the methods text"""
    names = ", ".join(regions)
    out = (f"which of {names} branched off first after a single arrival from the side of {source}, all at about the same time, or more "
           f"than one arrival" if len(regions) > 2 else f"one or more than one arrival of {names} from the side of {source}")
    out += ("; each claim groups histories of direct founding with histories that pass through unsampled populations, every founding being "
            "by few individuals")
    if origin:
        out += (f". In a second comparison the common ancestor of {names} came from {source}, {source} came from that ancestor (which may have "
                "crashed later), or both came from an unsampled population")
    return out


# --------------------------------------------------------------------------- #
def gadma_tables(summary_paths):
    demes_rows, epoch_rows, split_rows, mig_rows = [], [], [], []
    for p in summary_paths:
        with open(p) as fh:
            s = json.load(fh)
        key = {"set_id": s.get("set_id"), "order_id": s.get("order_id"), "topology": s.get("newick"),
               "time_units": s.get("time_units")}
        for d in s.get("demes", []):
            demes_rows.append({**key, "deme": d["name"], "extant": d["extant"],
                               "ancestors": ",".join(d["ancestors"]),
                               "proportions": ",".join(f"{x:.4g}" for x in d["proportions"]),
                               "start_time": d["start_time"], "end_time": d["end_time"],
                               "size_at_start": d["size_at_start"], "size_at_end": d["size_at_end"],
                               "n_epochs": len(d["epochs"])})
            for k, e in enumerate(d["epochs"], 1):
                epoch_rows.append({**key, "deme": d["name"], "epoch": k, **e})
        for sp in s.get("splits", []):
            split_rows.append({**key, "child": sp["child"], "ancestors": ",".join(sp["ancestors"]),
                               "time": sp["time"]})
        for m in s.get("migrations", []):
            mig_rows.append({**key, **m})
    return demes_rows, epoch_rows, split_rows, mig_rows


def write_workbook(path, sheets):
    from openpyxl import Workbook
    from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
    from openpyxl.utils import get_column_letter

    font = Font(name="Arial", size=10)
    bold = Font(name="Arial", size=10, bold=True, color="FFFFFF")
    title = Font(name="Arial", size=13, bold=True)
    head_fill = PatternFill("solid", fgColor="1F2933")
    thin = Border(bottom=Side(style="thin", color="CBD2D9"))

    wb = Workbook()
    ws = wb.active
    ws.title = "README"
    ws["A1"] = "demorigin results"
    ws["A1"].font = title
    ws["A2"] = "Each sheet holds one table reported by the pipeline. Values are as computed; nothing is rounded."
    ws["A2"].font = font
    r = 4
    for c, h in enumerate(("Sheet", "Contents", "Column", "Meaning"), 1):
        cell = ws.cell(r, c, h)
        cell.font, cell.fill = bold, head_fill
    for name, rows in sheets.items():
        if not rows:
            continue
        desc, cols = SHEET_DOCS.get(name, ("", {}))
        r += 1
        ws.cell(r, 1, name).font = Font(name="Arial", size=10, bold=True)
        ws.cell(r, 2, desc).font = font
        for col, meaning in cols.items():
            r += 1
            ws.cell(r, 3, col).font = font
            ws.cell(r, 4, meaning).font = font
    for col, w in zip("ABCD", (22, 70, 24, 70)):
        ws.column_dimensions[col].width = w
    for row in ws.iter_rows(min_row=5):
        for cell in row:
            cell.alignment = Alignment(wrap_text=True, vertical="top")

    for name, rows in sheets.items():
        if not rows:
            continue
        ws = wb.create_sheet(name[:31])
        cols = list(OrderedDict.fromkeys(k for row in rows for k in row))
        for c, h in enumerate(cols, 1):
            cell = ws.cell(1, c, h)
            cell.font, cell.fill = bold, head_fill
            cell.alignment = Alignment(vertical="center")
        for i, row in enumerate(rows, 2):
            for c, h in enumerate(cols, 1):
                v = row.get(h)
                if isinstance(v, (list, dict)):
                    v = json.dumps(v)
                elif isinstance(v, bool):
                    v = "yes" if v else "no"
                else:
                    v = num(v)
                cell = ws.cell(i, c, v)
                cell.font = font
                cell.border = thin
                if isinstance(v, float):
                    cell.number_format = "0.0000" if abs(v) < 1000 else "#,##0.00"
                elif isinstance(v, int):
                    cell.number_format = "#,##0" if abs(v) >= 10000 else "0"
        for c, h in enumerate(cols, 1):
            width = max([len(str(h))] + [len(str(rw.get(h, ""))) for rw in rows[:500]])
            ws.column_dimensions[get_column_letter(c)].width = min(max(10, width + 2), 60)
        ws.freeze_panes = "B2" if len(cols) > 1 else "A2"
        ws.auto_filter.ref = f"A1:{get_column_letter(len(cols))}{len(rows) + 1}"
    wb.save(path)


# --------------------------------------------------------------------------- #
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--versions", nargs="*", default=[])
    ap.add_argument("--run-info", default=None)
    ap.add_argument("--qc-dir", default=None)
    ap.add_argument("--origin-dir", default=None)
    ap.add_argument("--report-dir", default=None)
    ap.add_argument("--summaries", nargs="*", default=[])
    ap.add_argument("--structure-dir", default=None)
    ap.add_argument("--ci-dir", default=None)
    ap.add_argument("--popmap", default=None)
    ap.add_argument("--outdir", default=".")
    ap.add_argument("--version", action="version", version=VERSION)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    # ---------------- software versions ----------------
    procs = defaultdict(dict)
    for p in a.versions:
        for proc, tools in parse_versions_yml(p).items():
            procs[proc].update(tools)
    import importlib.metadata as md
    me = {"export_results": VERSION, "python": platform.python_version()}
    for pkg in ("openpyxl", "numpy"):
        try:
            me[pkg] = md.version(pkg)
        except Exception:
            pass
    procs["EXPORT_RESULTS"] = me
    run = {}
    if a.run_info and os.path.exists(a.run_info):
        with open(a.run_info) as fh:
            run = json.load(fh)
    procs["Workflow"] = {"Nextflow": run.get("nextflow_version", "NA"),
                         "demorigin": run.get("pipeline_version", "NA")}

    with open(os.path.join(a.outdir, "software_versions.yml"), "w") as fh:
        for proc in sorted(procs, key=lambda x: (x == "Workflow", x)):
            fh.write(f"{proc}:\n")
            for t, v in sorted(procs[proc].items()):
                fh.write(f"    {t}: {v}\n")
    by_tool = defaultdict(set)
    for proc, tools in procs.items():
        for t, v in tools.items():
            by_tool[(t, v)].add(proc.split(":")[-1])
    sw_rows = [{"tool": t, "version": v, "used_by": ", ".join(sorted(ps)),
                "citation": CITATIONS.get(t.lower(), "")}
               for (t, v), ps in sorted(by_tool.items(), key=lambda x: x[0][0].lower())]
    with open(os.path.join(a.outdir, "software_versions.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["tool", "version", "used_by", "citation"], delimiter="\t")
        w.writeheader()
        w.writerows(sw_rows)
    versions = {r["tool"].lower(): r["version"] for r in sw_rows}

    def v(t, step=None):
        """A tool's version; step: the one that step used, where steps use different ones."""
        own = [r["version"] for r in sw_rows if step and r["tool"].lower() == t and step in r["used_by"]]
        return own[0] if own else versions.get(t, "NA")
    def has(t):
        return versions.get(t, "NA") not in ("NA", "not installed", "stub")
    parts = [f"Analyses were run with demorigin v{v('demorigin')} in Nextflow v{v('nextflow')}."]
    mode = str((run.get("params") or {}).get("damage_mask_mode", "aware"))
    mask_txt = {"symmetric": "all reads at positions where deamination can change a genotype (reference C or T toward 5' "
                             "ends, G or A toward 3' ends of merged reads; masked whatever base a read shows, so both "
                             "alleles lose the same evidence)",
                "aware": "bases that could be deamination (T on reference C toward 5' ends, A on G toward 3' ends)",
                "all": "all bases"}.get(mode, "bases")
    if has("gatk4"):
        parts.append(f"Reads were trimmed with fastp v{v('fastp')} (overlapping pairs of historical specimens merged), "
                     f"mapped to the reference with bwa-mem2 v{v('bwa-mem2')}, and duplicates were marked with GATK "
                     f"v{v('gatk4')} MarkDuplicates; within each sample's measured "
                     f"damage tail (positions with ≥1% excess C→T/G→A) {mask_txt} were given base quality 0 before calling (pysam); reads were assigned to libraries so that duplicates "
                     f"were marked within libraries only. Alignment, duplication and "
                     f"damage (C→T by read position) statistics were computed with samtools and pysam. Genotypes "
                     f"were called per sample with GATK HaplotypeCaller in GVCF mode and jointly with GenomicsDBImport "
                     f"and GenotypeGVCFs; GATK hard-filter thresholds were applied in the VCF QC below.")
    hap = run.get("haploid_samples") or []
    if hap:
        parts.append(f"{len(hap)} sample{'s' if len(hap) > 1 else ''} known to be haploid ({', '.join(hap)}) "
                     + ("were called with HaplotypeCaller --sample-ploidy 1; their heterozygous calls were set to "
                        "missing and their genotypes made haploid" if has("gatk4")
                        else "had their heterozygous calls set to missing and their genotypes made haploid")
                     + " (bcftools +setGT, "
                       "+fixploidy), so each counted as one chromosome in the allele counts and spectra and as a "
                       "homozygous genotype in the distances, PCA, clonality test and ADMIXTURE; the per-population "
                       "call rate counted genotyped samples.")
    if any(r["used_by"].find("CALLABLE_SITES") >= 0 for r in sw_rows):
        parts.append("Callable sites were counted from the per-sample GVCFs under the same depth, genotype-quality, "
                     "per-population call-rate, maximum-depth and missingness rules as the SNPs, excluding positions "
                     "within the indel gap and other variant types, giving the genome-wide callable length "
                     "for absolute units and nucleotide diversity per callable bp (numerator and denominator under the "
                     "same per-population call rate).")
    if has("bcftools"):
        rel_thr = str((run.get("params") or {}).get("relatedness_threshold", "0.35"))
        rel_txt = ("" if rel_thr in ("0", "0.0") else
                   f"; relatedness within populations was estimated as 2× the KING-robust kinship for diploid pairs "
                   f"(Manichaikul et al. 2010) and, for pairs with a haploid sample, from allele sharing against its "
                   f"expectation on the same sites and genotype classes, with pairs ≥ {rel_thr} flagged as relatives"
                   + (" and one sample of each related group kept"
                      if str((run.get("params") or {}).get("remove_relatives", "false")).lower() == "true" else ""))
        _ran = [t for t, step in (("Site frequency spectra", "BUILD_SFS"), ("ψ", "PSI_ORIGIN"), ("diversity statistics", "DIVERSITY_CLINE"),
                                  ("DIYABC", "DIYABC_PREPARE"), ("the haplotype checks", "HAPLOTYPE_CHECKS"))
                if any(step in r["used_by"] for r in sw_rows)] or ["The analyses"]
        _every = _ran[0][0].upper() + _ran[0][1:] + "".join(", " + t for t in _ran[1:-1]) + (" and " + _ran[-1] if len(_ran) > 1 else "")
        parts.append(f"Variants were quality-filtered with bcftools v{v('bcftools', 'BCFTOOLS_FILTER')}, followed by sample-level QC "
                     f"(missingness, clone correction, PCA{rel_txt}) in Python. "
                     + (_every + " used all SNPs passing these filters "
                        "(linkage accounted for by block bootstraps over fixed-length genomic blocks and CLAIC); an "
                        "LD-thinned subset (one SNP per window) was used for ADMIXTURE, PCA, TreeMix and the "
                        "clonality test." if str((run.get("params") or {}).get("thin_all", "false")).lower() != "true"
                        else "SNPs were LD-thinned (one SNP per window) for all analyses."))
    if has("msprime"):
        parts.append(f"The effect of treating museum specimens as contemporary on the split times was estimated by "
                     f"parametric bootstrap: each population set's best model was simulated with msprime "
                     f"v{v('msprime')} with every sample at its collection time, the simulated spectra were refitted "
                     "with all samples treated as contemporary"
                     + (" (split and epoch times re-optimised as positive increments, sizes and migration held at "
                        "the fitted values)" if str((run.get("params") or {}).get("museum_bias_refit", "times")) == "times"
                        else " (all parameters re-optimised)")
                     + ", and the ratio of refitted to true split times "
                     "(relative to contemporary controls) was used to correct the dates.")
    if has("gadma"):
        parts.append(f"Joint site frequency spectra were projected in Python and demographic models were inferred "
                     f"with GADMA v{v('gadma')}" + (f" using the moments v{v('moments')} engine" if has("moments") else "")
                     + (f"; best models were exported as demes graphs (demes v{v('demes')}) and their "
                        "likelihoods recomputed with moments for topology comparison" if has("demes") else "") + ".")
    _pp = run.get("params") or {}
    if has("gadma") and str(_pp.get("ancestral_misid", "")).lower() == "true" \
            and str(_pp.get("ancestral", "none")) != "none":
        parts.append("The share of SNPs with misidentified ancestral alleles was estimated jointly with each model "
                     "(GADMA's p_misid; GADMA 2.0.3 ignores this option for structure models, which the pipeline "
                     "corrects), and applied to the expected spectrum in all later likelihood calculations.")
    if any(r["used_by"].find("TREE_CHECK") >= 0 for r in sw_rows):
        _topo = str(_pp.get("topologies", "all"))
        parts.append("The rooted tree of each set of three populations was read from its joint spectrum before model "
                     "fitting: the closest pair had the smallest mean pairwise difference (dXY; Nei & Li 1979) and, for "
                     "polarised spectra, the most shared derived alleles (outgroup f3 on the ancestral allele; Patterson "
                     "et al. 2012), with support from the block-bootstrap spectra. "
                     + {"supported": f"GADMA was fitted to that tree only when both statistics agreed in at least "
                                     f"{float(_pp.get('tree_min_support') or 0.95):.0%} of the bootstrap spectra, and to all "
                                     "three rooted trees otherwise; for sets with one fitted tree, the tree was therefore "
                                     "not chosen by GADMA's likelihood.",
                        "fixed": "GADMA was fitted to one tree per set, chosen by the user and not by its likelihood."}
                       .get(_topo, "GADMA was fitted to all three rooted trees of each set."))
    if any(r["used_by"].find("GADMA_CI") >= 0 for r in sw_rows):
        parts.append("Parameter 95% confidence intervals and the composite-likelihood AIC used to rank models were "
                     "computed with the Godambe information from block-bootstrapped spectra (Coffman et al. 2016).")
    if any(r["used_by"].find("GADMA_CI_REFIT") >= 0 for r in sw_rows):
        parts.append("Where Godambe intervals could not be computed for a set's best model, the model was locally "
                     "re-optimised (L-BFGS-B) and the Godambe intervals recomputed at the new optimum; failing that, "
                     "intervals were obtained by refitting the model to block-bootstrap spectra. The method used is "
                     "recorded for every interval.")
    if has("gadma"):
        parts.append("Agreement among GADMA repeats was assessed both by log-likelihood and by the divergence times "
                     "and population sizes of the repeats reaching the best likelihood.")
    if any(r["used_by"].find("DIYABC_FOREST") >= 0 for r in sw_rows):
        _own = str(_pp.get("diyabc_scenarios") or "") not in ("", "null", "None")
        _what = ("user-defined histories" if _own else
                 _routes_text(str(_pp.get("diyabc_source")), [x.strip() for x in str(_pp.get("diyabc_regions")).split(",") if x.strip()],
                              str(_pp.get("diyabc_test_origin")).lower() == "true"))
        parts.append(f"Colonisation histories were compared with DIYABC Random Forest (Collin et al. 2021; Pudlo et al. 2016; abcranger "
                     f"v{v('pyabcranger')}, DIYABC simulator {v('diyabc')}): {_what}. Per run, {int(float(_pp.get('diyabc_simulations') or 0)):,} "
                     f"data sets were simulated, equally many per claim, with the data's specimens and up to "
                     f"{int(float(_pp.get('diyabc_max_snps') or 0)):,} SNPs (minor-allele frequency ≥ {_pp.get('diyabc_min_maf')}, "
                     f"≥ {_pp.get('diyabc_min_distance')} bp apart); a random forest of {_pp.get('diyabc_trees')} trees on DIYABC's summary "
                     "statistics voted on the claim and on the single history. A run was used only when at most 10% of the data's statistics lay "
                     "outside the central 99% of the simulated values and at least 1% of the winning claim's simulations lay as far from the "
                     "centre on the first 12 principal axes. Runs were repeated without old specimens, without transitions and without "
                     "specimens flagged as mixed, where each applied. The prior sizes and times are relative: no dates are inferred.")
    if any(r["used_by"].find("HAPLOTYPE_CHECKS") >= 0 for r in sw_rows):
        parts.append("Recent crashes were read from stretches of genome without heterozygous sites within diploid specimens (cf. McQuillan "
                     "et al. 2008) and without opposite homozygotes between pairs of specimens (≥ 20 genotyped SNPs; between specimens, "
                     "mismatches with no other within a quarter of the length that counts as long were taken as genotyping errors). What counts "
                     "as long was read from the data: the shortest length, from 20 kb up, whose stretches fill at most 10% of the genome in the "
                     "most diverse population. The share of a specimen's genome in stretches longer than 0.5, 1, 2.5 and 5 times it, above that of the most diverse population, was fitted with f(1 + λL)e^(−λL), the "
                     "expectation for a share f of the genome tracing back to a single crash (cf. Palamara et al. 2012), where λ is twice the "
                     "crash's age in generations times the recombination and mutation rate per bp; ratios of λ give relative ages.")
    if any(r["used_by"].find("GENOTYPE_QC") >= 0 for r in sw_rows):
        parts.append("Samples were screened for mixtures of individuals by comparing the share of heterozygotes with a "
                     "minor-allele read fraction below 0.3 with its binomial expectation, and for reference bias by "
                     "Spearman correlation of each sample's divergence from the reference with its reference-allele share "
                     "at heterozygotes, missingness and mapping rate (permutation p-values).")
    if any(r["used_by"].find("CLONALITY") >= 0 for r in sw_rows):
        parts.append("Multilocus linkage disequilibrium within populations was measured with the standardised index "
                     "of association r̄d (Agapow & Burt 2001), over all loci and over pairs of loci in different "
                     "linkage blocks (different contigs, or windows of --clonality_block_bp apart on one), with "
                     "significance from per-locus permutations.")
    if has("gadma"):
        parts.append("Each best model's fit was assessed from Anscombe residuals of the observed against the "
                     "optimally scaled model spectrum; when several population sets were fitted, their best topologies were "
                     "tested for compatibility by combining their rooted triplets with the BUILD algorithm "
                     "(Aho et al. 1981).")
    if any(r["used_by"].find("INTRODUCTIONS") >= 0 for r in sw_rows):
        parts.append("Separate lineages (introductions) per region were counted on a sample tree: neighbour joining "
                     "(Saitou & Nei 1987) on the allele-sharing distance between samples over all SNPs, rooted on the "
                     "outgroup, with support from trees on block-bootstrapped genomic blocks; a region was taken to "
                     "hold more than one lineage when a clade joining some but not all of its samples with samples of "
                     "other regions had ≥ 70% support. The analysis was repeated on transversions. Each sample's "
                     "closest region was found by outgroup f3 and tested with f4 (Patterson et al. 2012), with "
                     "delete-one-block jackknife standard errors.")
        if any(r["used_by"].find("LINEAGE_DATING") >= 0 for r in sw_rows):
            parts.append("Lineages of regions holding more than one were each fitted with their source population "
                         "(the population most of their samples shared most drift with) as a two-population GADMA "
                         "model with a founding epoch after the split, dating each introduction, and compared with "
                         "the oldest collection year of their specimens.")
    if any(r["used_by"].find("TEMPORAL_SIGNAL") >= 0 for r in sw_rows):
        parts.append("Temporal signal in the collection years of the specimens was tested by regressing each specimen's "
                     "share of derived alleles at polarised transversion SNPs on its collection year (root-to-tip "
                     "regression, cf. Rambaut et al. 2016), with a 95% block-bootstrap interval for the slope and "
                     "date-randomisation tests over all specimens and within populations; the slope, scaled by "
                     "polarised SNPs per callable site, gives the substitution rate per site per year.")
    _p = run.get("params") or {}
    if has("gadma") and str(_p.get("mutation_rate") or "") in ("", "null", "None"):
        parts.append("No mutation rate was given, so model times are relative (comparable between population sets, not generations).")
    if any(r["used_by"].find("PSI_ORIGIN") >= 0 for r in sw_rows):
        parts.append("Directionality of spread was estimated with the ψ statistic and a time-difference-of-arrival "
                     "origin search (Peter & Slatkin 2013).")
    if any(r["used_by"].find("DIVERSITY_CLINE") >= 0 for r in sw_rows):
        parts.append("Heterozygosity–distance clines followed Ramachandran et al. (2005), and Tajima's D "
                     "(Tajima 1989) was computed from projected spectra.")
    if has("matplotlib"):
        parts.append(f"Figures were drawn with matplotlib v{v('matplotlib')}.")
    methods = " ".join(parts)
    with open(os.path.join(a.outdir, "software_methods.md"), "w") as fh:
        fh.write("# Software and methods\n\n" + methods + "\n\n## Versions\n\n| Tool | Version | Used by |\n|---|---|---|\n")
        for r in sw_rows:
            fh.write(f"| {r['tool']} | {r['version']} | {r['used_by']} |\n")
        fh.write("\n## References\n\n")
        refs = (["fastp", "bwa-mem2", "gatk4"] if has("gatk4") else [])
        for k in refs:
            fh.write(f"- {CITATIONS[k]}\n")
        for k in ("nextflow", "bcftools", "gadma", "moments", "dadi", "demes", "godambe", "build", "psi", "cline", "tajima", "rbard", "king", "nj", "fstats",
                  "dxy", "hudson_fst", "diyabc", "abcrf", "roh", "ibd_length", "tempest", "numpy", "scipy", "matplotlib"):
            fh.write(f"- {CITATIONS[k]}\n")

    # ---------------- workbook ----------------
    dirs = [a.report_dir, a.origin_dir, a.qc_dir]
    sheets = OrderedDict()
    vtsv = find([a.report_dir], "summary_verdicts.tsv")
    vfile = find([a.report_dir], "summary_verdicts.txt")
    if vtsv:   # grouped: answers, caveats, data notes
        sheets["Summary"] = read_tsv(vtsv)
    elif vfile:
        with open(vfile) as fh:
            sheets["Summary"] = [{"finding": l.strip()} for l in fh if l.strip() and not l.startswith("## ")]
    if run:
        info = [{"field": k, "value": run[k]} for k in
                ("pipeline_version", "nextflow_version", "run_name", "start", "profile", "container_engine",
                 "command_line") if k in run]
        info += [{"field": f"params.{k}", "value": str(val)} for k, val in sorted(run.get("params", {}).items())]
        sheets["Run_info"] = info
    sheets["Read_mapping"] = read_tsv(find([a.qc_dir], "read_mapping_qc.tsv"))
    sheets["Callable_sites"] = read_tsv(find([a.qc_dir], "callable_sites.tsv"))
    sheets["Genotype_QC_samples"] = read_tsv(find([a.qc_dir], "genotype_qc_samples.tsv"))
    sheets["Genotype_QC_populations"] = read_tsv(find([a.qc_dir], "genotype_qc_populations.tsv"))
    sheets["QC_site_filters"] = read_tsv(find([a.qc_dir], "*site_filter_summary.tsv"))
    sheets["QC_samples"] = read_tsv(find([a.qc_dir], "sample_qc.tsv"))
    sheets["QC_clone_groups"] = read_tsv(find([a.qc_dir], "clone_groups.tsv"))
    sheets["QC_relatedness"] = read_tsv(find([a.qc_dir], "relatedness.tsv"))
    sheets["QC_PCA"] = read_tsv(find([a.qc_dir], "pca.tsv"))
    sheets["Population_stats"] = read_tsv(find(dirs, "diversity_by_pop.tsv"))
    sheets["Psi_pairs"] = read_tsv(find(dirs, "psi_pairs.tsv"))
    sheets["Psi_specimen_pairs"] = read_tsv(find(dirs, "psi_specimen_pairs.tsv"))
    sheets["Psi_specimen_points"] = read_tsv(find(dirs, "psi_specimen_points.tsv"))
    sheets["Origin_estimates"] = read_tsv(find([a.report_dir], "origin_estimates.tsv"))
    sheets["Temporal_signal"] = read_tsv(find([a.report_dir], "temporal_signal.tsv"))
    sheets["Population_refinement"] = read_tsv(find([a.report_dir], "population_refinement.tsv"))
    sheets["Tree_check"] = read_tsv(find([a.report_dir], "tree_check.tsv"))
    for name, tsv in (("DIYABC_claims", "diyabc_groups"), ("DIYABC_histories", "diyabc_histories"), ("DIYABC_runs", "diyabc_runs"),
                      ("DIYABC_origin", "diyabc_origin_groups"), ("DIYABC_origin_histories", "diyabc_origin_histories"),
                      ("DIYABC_origin_runs", "diyabc_origin_runs"),
                      ("Haplotype_specimens", "haplotype_specimens"), ("Haplotype_pop_pairs", "haplotype_population_pairs"),
                      ("Haplotype_specimen_pairs", "haplotype_specimen_pairs"), ("Haplotype_linkage", "haplotype_linkage")):
        sheets[name] = read_tsv(find([a.report_dir], tsv + ".tsv"))
    sheets["Topology_ranking"] = read_tsv(find([a.report_dir], "topology_ranking.tsv"))
    sheets["Model_tests"] = read_tsv(find([a.report_dir], "model_tests.tsv"))
    d, e, s, m = gadma_tables(a.summaries)
    sheets["GADMA_demes"], sheets["GADMA_epochs"], sheets["GADMA_splits"], sheets["GADMA_migration"] = d, e, s, m
    sheets["Ancestral_alleles"] = read_tsv(find([a.qc_dir], "ancestral_alleles.summary.tsv"))
    sheets["Sensitivity_populations"] = read_tsv(find([a.qc_dir], "sensitivity_populations.tsv"))
    sheets["Sensitivity_psi"] = read_tsv(find([a.qc_dir], "sensitivity_psi.tsv"))
    sheets["Sensitivity_samples"] = read_tsv(find([a.qc_dir], "sensitivity_samples.tsv"))
    sheets["Sensitivity_specimens"] = read_tsv(find([a.qc_dir], "sensitivity_specimens.tsv"))
    ci_rows = []
    refit_rows = []
    for run_id, c in sorted(gci.load_ci_dir(a.ci_dir).items()):
        for r in c.get("parameters", []):
            ci_rows.append({"run": run_id, "time_units": c.get("time_units"), "n_bootstrap": c.get("n_bootstrap"), **r})
        if c.get("refit"):
            rf = c["refit"]
            refit_rows.append({"run": run_id, **{k: (json.dumps(v) if isinstance(v, (dict, list)) else v)
                                                 for k, v in rf.items()}})
    sheets["GADMA_parameter_CI"] = ci_rows
    sheets["GADMA_CI_refit"] = refit_rows
    rep_rows = []
    for pth in a.summaries:
        with open(pth) as fh:
            sm = json.load(fh)
        for rp in sm.get("repeats", []):
            rep_rows.append({"set_id": sm.get("set_id"), "order_id": sm.get("order_id"), **rp})
    sheets["GADMA_repeats"] = rep_rows
    run_rows = []
    for pth in a.summaries:
        with open(pth) as fh:
            sm = json.load(fh)
        run_rows.append({k: sm.get(k) for k in ("run_id", "set_id", "order_id", "model_id", "units_mode",
                                                 "times_comparable_across_sets", "sfs_site_fraction",
                                                 "sfs_snp_subsample", "genome_callable_length", "callable_length_source",
                                                 "effective_sequence_length", "gadma_runtime_seconds", "gadma_resumes",
                                                 "gadma_result_reused", "model_chosen_by", "model_loglik",
                                                 "repeat_convergence", "time_units")})
    sheets["GADMA_runs"] = run_rows
    sheets["Goodness_of_fit"] = read_tsv(find([a.report_dir], "goodness_of_fit.tsv"))
    sheets["Repeat_parameters"] = read_tsv(find([a.report_dir], "repeat_parameters.tsv"))
    sheets["Clonality_rbard"] = read_tsv(find([a.qc_dir], "clonality_rbard.tsv"))
    sheets["Trio_consistency"] = read_tsv(find([a.report_dir], "trio_consistency.tsv"))
    sheets["Trio_time_order"] = read_tsv(find([a.report_dir], "trio_time_order.tsv"))
    sheets["Pilot_summary"] = read_tsv(find([a.report_dir], "pilot_summary.tsv"))
    sheets["Split_timeline"] = read_tsv(find([a.report_dir], "split_timeline.tsv"))
    sheets["Lineage_dates"] = read_tsv(find([a.report_dir], "lineage_dates.tsv"))
    sheets["Split_timeline_checks"] = read_tsv(find([a.report_dir], "split_timeline_checks.tsv"))
    mb_rows = []
    for f in sorted(glob.glob(os.path.join(a.ci_dir, "**", "*.museum_bias.tsv"), recursive=True)) if a.ci_dir else []:
        sid = os.path.basename(f).replace(".museum_bias.tsv", "")
        mb_rows += [dict({"set_id": sid}, **r) for r in read_tsv(f)]
    sheets["Museum_bias"] = mb_rows
    if a.structure_dir:
        import structure_io as sio
        pm = {r["sample"]: r["population"] for r in sheets.get("QC_samples", [])}
        if a.popmap and os.path.exists(a.popmap):
            for line in open(a.popmap):
                f = line.split()
                if len(f) >= 2 and not line.startswith("#"):
                    pm.setdefault(f[0], f[1])
        adm = sio.read_admixture(a.structure_dir)
        if adm:
            sheets["ADMIXTURE_CV"] = [{**r, "best": "yes" if r["K"] == adm["best_K"] else ""} for r in adm["cv"]]
            q_rows = []
            for K in sorted(adm["Q"]):
                for smp, q in zip(adm["samples"], adm["Q"][K]):
                    q_rows.append({"sample": smp, "population": pm.get(smp, ""), "K": K,
                                   **{f"cluster_{i + 1}": float(v) for i, v in enumerate(q)}})
            sheets["ADMIXTURE_Q"] = q_rows
        sheets["F3_admixture"] = read_tsv(find([a.structure_dir], "*_f3_admixture.tsv"))
        sheets["F3_outgroup"] = read_tsv(find([a.structure_dir], "*_f3_outgroup.tsv"))
        sheets["F4_D"] = read_tsv(find([a.structure_dir], "*_f4.tsv"))
        sheets["Introductions"] = read_tsv(find([a.structure_dir], "*introductions_regions.tsv"))
        sheets["Introduction_clades"] = read_tsv(find([a.structure_dir], "*introductions_clades.tsv"))
        sheets["Sample_sources"] = read_tsv(find([a.structure_dir], "*introductions_sample_sources.tsv"))
        sheets["Lineages"] = read_tsv(find([a.structure_dir], "*introductions_lineages.tsv"))
        tmx = sio.treemix_models(a.structure_dir)
        best = sio.best_treemix(tmx)
        sheets["TreeMix_models"] = [{"m": t["m"], "loglik": t["loglik"], "variance_explained": t["variance_explained"],
                                     "chosen": "yes" if best and t["m"] == best["m"] else "", "tree": t["tree"]}
                                    for t in tmx]
        sheets["TreeMix_migrations"] = [mg for t in tmx for mg in t["migrations"]]
    sheets["Software_versions"] = sw_rows
    sheets["References"] = [{"key": k, "reference": c} for k, c in CITATIONS.items()]
    write_workbook(os.path.join(a.outdir, "demorigin_results.xlsx"), sheets)
    print("sheets:", ", ".join(k for k, rows in sheets.items() if rows))


if __name__ == "__main__":
    main()
