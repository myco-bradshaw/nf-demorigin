# demorigin

Demographic modelling with **GADMA2** plus inference of the **geographic origin and spread** of any species (fungi, plants, animals; haploid, diploid or mixed), for the populations you choose, starting from a **raw** population VCF (QC is built in) — or from reads/BAMs, which it maps and genotypes with **GATK4** first (`--input`). Built to the nf-core layout (modules / subworkflows / workflows, `nextflow_schema.json` with nf-schema, `conf/base.config` resource labels, `conf/modules.config` publishing, `versions.yml` per module, `-profile test`, stubs).

```
samplesheet (--input) ─► FASTP ─► BWAMEM2 ─► MARKDUPLICATES ─► [historical: DAMAGE_MASK] ─► HAPLOTYPECALLER ─► JOINT_GENOTYPING ─┐
                                                                                                                          │ raw VCF
        ┌─────────────────────────────────────────────────────────────────────────────────────────────────────────────────┘
raw VCF ─► VCF_SITE_FILTER ─► VCF_SAMPLE_QC ─► BCFTOOLS_FILTER ─┐   (QC; --skip_qc for pre-filtered VCFs)
                                                                 │
        ┌────────────────────────────────────────────────────────┘
VCF ────┴──────────────┬─► BUILD_SFS ─► GADMA ─► GADMA_SUMMARIZE ─┐   (one run per population set × candidate topology)
                        ├─► PSI_ORIGIN  (ψ + TDOA, block bootstrap) ├─► REPORT ─► demorigin_report.html + figures
                        └─► DIVERSITY_CLINE (He ~ distance)        ─┘
```

## Adapting to your data

Nothing in the pipeline is tied to one organism or study. What you supply:

| You supply | How | Notes |
|---|---|---|
| Genotypes | `--vcf` (any caller) or `--input` reads/BAMs + `--reference` | haploid, diploid, or haploid samples among diploid ones (`--sample_ploidy`) |
| Which sample is in which population | `--popmap` (VCF route) or the samplesheet's `population` column | any population names |
| **Which populations to analyse** | `--populations 'A,B,C'`, a file of names, or a populations table | default: all; the outgroup is always kept |
| Samples to leave out | `--exclude_samples 'S1,S2'` or a file | e.g. a failed library, without editing the popmap |
| Where each population is | `--pop_coords` or the populations table | population centroids, decimal degrees |
| An outgroup (optional) | `--outgroup_pop`, or `--outgroup_genomes` | polarises alleles; without one the spectra are folded |
| Where the origin may be | `--origin_pops` or the table's `origin` column | e.g. the native range; default all |
| Dating (optional) | `--mutation_rate`, `--generation_time`, ranges | `--dating_threshold_year` compares each split with a year that matters to your question (none by default) |
| Your cluster (optional) | `-c conf/slurm_tiered.config` with `--slurm_queues`, `--slurm_hours` | or `-profile slurm` with one partition |

The quickest start is `python3 scripts/demorigin_setup.py`, which lists the populations it finds in your data and asks which to use; or copy **`assets/params_template.yml`**, fill it in, and run with `-params-file`.

**Choosing populations at run time.** The same data can be analysed for different questions without editing any input file:

```bash
nextflow run demorigin -profile singularity -params-file my_params.yml --populations 'Asia,Oceania,Americas'
nextflow run demorigin -profile singularity -params-file my_params.yml --populations focal_pops.txt --outdir results_focal
```

- Unselected samples drop out before QC; on the reads route they are not even mapped. Population names are checked against the data, and an unknown name stops the run with the list of names present.
- At least two ingroup populations must remain. `--pop_sets`, `--origin_pops` and `--sample_coords` should name only selected populations.
- The log lists the populations analysed and those left out.

**A populations table** (`assets/populations_template.csv`) keeps everything about the populations in one file and replaces `--pop_coords`:

```
population,include,latitude,longitude,role,origin
PopA,yes,13.75,100.50,ingroup,yes
PopB,yes,-27.47,153.03,ingroup,yes
PopC,yes,18.47,-66.11,ingroup,no
PopD,no,40.71,-74.01,ingroup,no
OUTGROUP,yes,,,outgroup,no
```

- `include`: `no` leaves a population out (blank = yes). Only `population` is required; column names are case-insensitive (`pop`, `lat`, `lon` also work).
- `role` and `origin` are checked against `--outgroup_pop` and `--origin_pops`: give those too (the error message names the exact values), so the table and the run settings cannot disagree.
- Run with `--populations populations.csv --pop_coords false`, or set `pop_coords: null` in the params file.

## Why three lines of evidence

GADMA infers a population tree, sizes, split times and migration rates — but it never places ancestors in space. So "site of origin" is answered by combining:

| Evidence | What it gives | Requirement |
|---|---|---|
| **GADMA topology comparison** | Which population is the first-diverging (ancestral) lineage; timing and direction of splits and gene flow | ≤ 3 populations per set |
| **ψ directionality index + TDOA** (Peter & Slatkin 2013) | A point estimate of the expansion origin with bootstrap CI, and an ordering of populations by distance from it | Polarised alleles (outgroup or INFO/AA), ≥ 3 populations with coordinates |
| **Diversity cline** (serial founder effect) | Location from which heterozygosity declines most steeply | ≥ 3 populations with coordinates |

**How topologies are tested.** GADMA labels populations "most ancient first", and the most recently formed population joins the next split, so label order *is* the topology. For each set of 3 populations the pipeline runs GADMA once per distinct rooted topology (3 runs; swapping labels 2 and 3 gives an equivalent model) and recomputes the log-likelihood of each best model from its demes graph against the same SFS with moments. All runs in a set have the same number of parameters, so ΔlogL is directly comparable (= ΔAIC/2).

The report then checks agreement: is the population nearest the ψ origin also GADMA's ancestral lineage?

## Starting from reads: GATK4 variant calling (`--input`)

Give a samplesheet and the reference instead of `--vcf`/`--popmap`:

```bash
nextflow run demorigin/ -profile conda --input samples.csv --reference genome.fa --pop_coords coords.csv ...
```

```
sample,population,fastq_1,fastq_2,bam,is_historical,year,library,gvcf,ploidy
CUB001,Asia,reads/CUB001_R1.fq.gz,reads/CUB001_R2.fq.gz,,,2019,,,
CUB002,Asia,reads/CUB002_L1_R1.fq.gz,reads/CUB002_L1_R2.fq.gz,,,2021,,,
CUB002,Asia,reads/CUB002_L2_R1.fq.gz,reads/CUB002_L2_R2.fq.gz,,,2021,,,
MUS1904,Americas,reads/MUS1904_A_R1.fq.gz,reads/MUS1904_A_R2.fq.gz,,,1904,MUS1904_libA,,
MUS1904,Americas,reads/MUS1904_B_R1.fq.gz,reads/MUS1904_B_R2.fq.gz,,,1904,MUS1904_libB,,
OLD07,Australia,,,bams/OLD07.bam,true,,,,
CUL03,Australia,reads/CUL03_R1.fq.gz,reads/CUL03_R2.fq.gz,,false,2021,,,haploid
CUB050,Asia,,,,,2018,,gvcf/CUB050.g.vcf.gz,
```

- One row per sequencing unit (lane, library or BAM); rows with the same `sample` are merged before duplicate marking. Single-end reads: leave `fastq_2` blank.
- A BAM must be aligned to `--reference`, and a GVCF called against it. Both are checked at the start: contig names and lengths must match the reference, and a GVCF must hold one sample. A file from another genome build stops the run within seconds with the differences listed, instead of failing hours later in GenomicsDB, or giving wrong genotypes when contig names coincide. Its own read groups are kept: a BAM holding several libraries keeps them apart for duplicate marking. Only the sample name (SM) is set to the samplesheet's; a missing LB becomes the sample name, and reads without a read group get one. If you give a `library` for a BAM row, every read gets that one library instead.
- **`library`**: duplicates are only marked between reads of the *same* library. Reads from different libraries cannot be PCR copies of one another, and with short museum fragments many independent molecules share a start position by chance, so treating two libraries as one throws real data away. Blank = all of a sample's rows are one library (the usual case: one library on several lanes). Give each library its own name when a specimen has several (e.g. a re-extraction).
- **`gvcf`**: an existing per-sample GVCF made against the same `--reference` (e.g. published by an earlier run in `variant_calling/gvcf/`). The sample then skips trimming, mapping and calling and goes straight into joint genotyping, so adding new specimens costs only their own calling plus one joint step. It must be the sample's only row; a `.tbi` next to it is used, otherwise it is indexed. It gets no mapping or damage QC, and if it is historical it must already have been called from damage-masked reads (a warning reminds you).
- **`ploidy`** (optional; `haploid`/`diploid`, blank = `--ploidy`): see *Haploid samples among diploid ones* below.
- Relative paths are resolved against the samplesheet's folder.
- Read names: both files of a pair must list the same reads in the same order. Mate suffixes are removed before mapping, both `/1` `/2` and the `.1` `.2` after the spot number that SRA downloads often carry (`@SRR123.45.1` / `@SRR123.45.2`), which bwa-mem2 otherwise rejects. Files whose first reads differ in any other way stop the run with a message.
- `is_historical` blank → historical when `year` < `--old_sample_year` (default 1950). The years also become the `--sample_years` table for the old-specimen analyses (unless you give one), and the popmap is built from `population` (unless you give `--popmap`, e.g. to regroup samples without recalling).

**Steps.**
1. `PREPARE_REFERENCE`: `.fai`, `.dict` and bwa-mem2 index, once.
2. `FASTP`: adapter/quality trimming, minimum length `--min_read_length` (36). **Historical** paired units also have their overlapping pairs **merged**: museum fragments are often shorter than the read length, so merging gives each molecule once, with both of its ends and with overlap errors corrected (minimum length `--historical_min_read_length`, 30).
3. `BWAMEM2_MEM`: merged fragments are mapped as single reads, the remaining pairs as pairs, with read group SM = sample.
4. `MARKDUPLICATES` (GATK): all units of a sample together, comparing reads within each library (read-group `LB` from the `library` column); duplicates are flagged, and HaplotypeCaller ignores them.
   - MarkDuplicates compares an unpaired read by its 5′ end only. For a **merged** pair the read is the whole molecule, so two merged reads that share a start but end elsewhere are different molecules. With short museum fragments such coincidences are common: in duplicate-free test data, MarkDuplicates discarded 3.5% of merged reads this way.
   - Merged pairs are therefore mapped in their own read group (`<sample>.<unit>.merged`, same library). `bin/dedup_merged.py` then re-marks them by **both ends** (library, contig, unclipped start and end, strand), keeping the read with the highest summed base quality. Read pairs keep MarkDuplicates' marks.
   - The read-mapping table reports merged-fragment duplicates both ways.
   - Supplied BAMs: the pipeline cannot tell their merged reads from single-end ones, so they keep 5′-only marking, unless their merged reads sit in read groups whose ID ends in `.merged`. FASTQ input avoids this.
5. `BAM_QC` + `MAPPING_SUMMARY`: mapping rate, duplicate rate, non-duplicate depth, fragment length, and the **damage profile** (C→T by distance from the 5′ end, G→A from the 3′ end of merged reads), measured *before* masking. Flags samples that map poorly (`--min_mapping_rate` 0.5: contamination or a divergent reference) or have low depth (`--min_mean_depth` 5). It also flags samples whose damage disagrees with their label: a historical sample with almost no terminal C→T is either very well preserved or mostly modern contaminant DNA, and a "modern" sample with an aDNA pattern is probably a mislabelled old specimen that skipped merging and masking.
6. `DAMAGE_MASK` (`bin/mask_damage.py`): within *n* bases of a molecule end, bases that **could be deamination** get base quality 0, so HaplotypeCaller ignores them:
   - a T where the reference has C, toward the 5′ end of every read;
   - an A where the reference has G, toward the 3′ end of merged and single-end reads.

   All other bases keep their information (`--damage_mask_mode aware`, default; `all` masks every tail base).
   - **Allele asymmetry.** This rule touches only reads that differ from the reference. At a C/T or G/A polymorphism the alt reads in the tail lose evidence and the reference reads do not, and damage that turns a real C allele into a reference T is not caught. In principle that pulls museum samples toward the reference at transition hets by ~1–2%.
   - In the test data it was not measurable: the historical samples' reference share at true transition hets was 0.501, against 0.529 at transversions. The genotype QC measures the same contrast on your data and warns if transitions show a reference excess.
   - `--damage_mask_mode symmetric` masks every read at reference C/T (5′) and G/A (3′) positions, whatever base it shows, so both alleles lose the same evidence. That is about half of the tail bases. In the test data it cost the historical samples heterozygote recall (0.93 → 0.88; more true hets became missing or homozygous) and ~5 points of missingness. Use it when the genotype QC reports the transition excess.

   In the test data the default rule blanked 2% of tail bases instead of all of them:
   - the historical samples' missingness fell from 0.51 / 0.42 to 0.27 / 0.21;
   - one of them no longer failed the sample QC;
   - their genotype concordance rose from 0.992 / 0.980 to 0.996 / 0.989;
   - damage-type false SNPs stayed at 3, the same as full masking.

   One cost: at a true C/T SNP, a T allele within the tail of a historical read gives no support, so such alleles need a little more coverage.

   With `--damage_mask_bp auto` (default), *n* is each sample's own **damage tail** from its BAM_QC profile: the furthest position from either molecule end where C→T (5′) or G→A (3′) still exceeds the interior rate by `--damage_mask_threshold` (0.01), capped at `--damage_mask_max` (10).
   - Every sample is judged by its data. A well-preserved specimen loses nothing; a heavily damaged one loses 7–10 bp; an old specimen mislabelled as modern is masked anyway.
   - Too few reads to measure a profile: 3 bp for historical samples, 0 for the others.
   - A number instead of `auto` masks that many bases in historical samples only.
   - The masks used are listed in the report. The VCF-level damage proxy and `--transversions_only` remain available on top.
7. `HAPLOTYPECALLER` per sample in GVCF mode (the sample's `ploidy`, else `--ploidy haploid` → ploidy 1, otherwise 2; dikaryotic fungal tissue is called as diploid), with base/mapping quality ≥ 20.
8. `JOINT_GENOTYPING`: GenomicsDBImport over all contigs (small contigs packed into shared partitions, so fragmented assemblies work) and GenotypeGVCFs, in one job.

The cohort VCF then goes through the normal **VCF QC**. Its GATK hard filters (QD < 2, FS > 60, MQ < 40, SOR > 3, MQRankSum < −12.5, ReadPosRankSum < −8; `--gatk_hard_filters`), QUAL, depth and genotype masking apply exactly as they would to a VCF you called yourself. The report gets a "Read mapping and variant calling" section (per-sample table, damage-profile and depth plots), and the workbook a `Read_mapping` sheet.

**Memory.** GATK steps leave part of the task memory outside the Java heap: 20% for HaplotypeCaller, 30% for GenomicsDB, which works largely in native memory. A Java out-of-memory error (`bin/gatk_oom.sh`) or a kill is retried twice, with the memory growing each attempt.

**Callable sites (`CALLABLE_SITES`).** After sample QC, the per-sample GVCFs of the retained samples give, for every position, whether each sample is callable under the *same* rules the VCF QC applies to the SNPs:
- genotype depth ≥ `--min_gt_depth` and GQ ≥ `--min_gq` (reference blocks included);
- each population at `--min_pop_call_rate`;
- summed depth (over all samples, like INFO/DP) at most the **same cap** the site filter applied to the SNPs (from its summary);
- not within `--snp_gap` bp of an indel and not at another variant type (multiallelic sites, MNPs), where the site filter cannot keep a SNP; read from the raw joint VCF, with the same window bcftools `--SnpGap` uses;
- `--max_missing` if set, counted over all samples including the outgroup, as bcftools does for the SNPs.

The per-population counts pass the same depth, indel and missingness masks, and π per callable bp counts a SNP for a population only where that population passes its call rate (the rule its callable bp uses). Before 1.13.0 neither held: the numerator took every SNP and the denominator skipped the depth cap, inflating π per bp by 1–3% in the test data, more for populations with more missing data.

**Site-quality filters.** QUAL and the GATK hard filters remove SNPs but have no invariant-site counterpart, so if the removed SNPs were real, θ, sizes and split times in absolute units come out too small by the share removed (dates too recent: biased toward a recent, human-mediated split). The share is in `callable_sites.json` (`site_quality_snp_survival`) and the report. `--scale_length_by_site_filters` scales the callable length by it; it is off by default because these filters also remove false SNPs, so the truth lies between the two.

With `--skip_qc` the SNPs get no genotype masking or depth cap, so the callable sites are counted without them too (any called position), with a warning.

This gives the genome-wide **callable length** for absolute units. With `--input --mutation_rate …` and no `--callable_length`, GADMA uses it automatically, so the length matches the SNPs instead of being a guess. It also gives per-population and per-sample callable bp for diversity per callable base pair (`callable_sites.tsv`, Excel `Callable_sites`).

**Cost.** On a ~50 Mb genome, mapping and HaplotypeCaller take roughly 0.5–3 h per sample at 10–30× and run side by side; joint genotyping is one job that grows with the sample count. Per-sample GVCFs are published (`--save_gvcf`), so adding samples later only needs the new ones called plus a new joint-genotyping step. Duplicate-marked BAMs are published only with `--save_alignments`.

**Transversions-only, thinning and absolute units (all routes).** `--transversions_only` (and thinning, when `--thin_all` puts the thinned set into the SFS) remove SNPs but not invariant sites, so the spectrum then represents only that share of the callable genome. `BCFTOOLS_FILTER` records the share of SNPs kept (`snp_subsample` in its filter log and the VCF header). In absolute units GADMA's sequence length is scaled by it.
- Before 1.9.0 this was missing, so with the default thinning and `--callable_length` the length was far too long: θ, and with it Ne and all absolute times, came out too small by about that factor.
- Relative units are unaffected (one factor shared by every set).

## VCF QC (runs by default)

**1. Site and genotype filters** (`VCF_SITE_FILTER`, bcftools). Each rule is applied only if the annotation exists in your VCF header, so it works with GATK, bcftools or freebayes output:

| Step | Rule | Parameter |
|---|---|---|
| Indel proximity | drop SNPs within N bp of an indel | `--snp_gap 5` |
| Variant type | biallelic SNPs only | – |
| Site quality | `QUAL < 30`; GATK hard filters QD<2, FS>60, MQ<40, SOR>3, MQRankSum<−12.5, ReadPosRankSum<−8 | `--min_qual`, `--gatk_hard_filters` |
| Excess depth | `INFO/DP > 2 × median` (collapsed paralogs/repeats) | `--max_depth_factor` |
| Genotype masking | GT → missing where `FMT/DP < 8` or `FMT/GQ < 20` (per sample, not per site) | `--min_gt_depth`, `--min_gq` |
| Haploid masking | with `--ploidy haploid`, heterozygous calls → missing; with per-sample ploidy, only the haploid samples' (made haploid) | `--ploidy`, `--sample_ploidy` / samplesheet `ploidy` |

**Why the depth floor is 8.** The genotype mask must not depend on the genotype. With few reads, a diploid homozygote cannot reach GQ 20 (it gains about 3 per read, so it needs ~7), but a heterozygote with both alleles seen can. A lower floor therefore keeps low-depth genotypes almost only when they are heterozygous.
- **Measured on the calling test** (real GATK, 10×, against the simulated truth): at depth 4–5 the filter kept 74% of true heterozygotes and 0.3% of true homozygotes; at 6–7, 89% and 39%; from 8 up, 97% and 94%.
- **Effect per sample:** with a floor of 4 (the default before 1.18), heterozygosity was 11–30% too high, most in a historical sample. With 8 it was within 0–7%, for about 10 points more missing genotypes. π per callable bp went from 12% above the simulated value to 1.5% below.
- **Why it matters here:** the inflation grows as coverage falls, so it differs between museum and fresh specimens and between populations. It biases the diversity cline, ψ and the singleton end of the SFS, the signals used for origin and bottlenecks.
- The run warns when `--min_gt_depth` is below `--min_gq`/3 + 1. Haploid calls are not affected, but share the floor.
- The callable sites use the same rule, so absolute units stay consistent.

**2. Sample QC** (`VCF_SAMPLE_QC`):
- **Popmap check.** VCF samples missing from the popmap are dropped and reported; popmap samples missing from the VCF are listed.
- **Missingness.** Samples above `--max_sample_missing 0.5` are removed. Old specimens (collected before `--old_sample_year`, from `--sample_years` or the samplesheet) can get a looser cap with `--max_sample_missing_old` (say 0.9), so the few that carry the temporal signal are not lost to missingness alone. Samples kept that way are listed in the QC warnings, and the old-specimen sensitivity analysis shows whether results depend on them. A sample with almost no calls (missing near 1) adds nothing at any cap.
- **Clone correction.** Pairwise distances are computed on 20,000 random SNPs. Samples within `--clone_threshold 0.005` are grouped into multilocus genotypes, and the one with the least missing data is kept.
  - Distances use **transversions only** when there are ≥ 2,000 of them, so C→T damage in a museum specimen does not separate it from its modern clone.
  - When a low-coverage pair shares fewer than 500 sites in the subsample, it is re-scored on all sites. Pairs still under 500 shared sites are listed as unresolved (`clone_pairs_unresolved`), not silently passed.
  - In tests, a 98%-missing, damaged copy of a modern sample was detected; the previous version skipped it.
  - Check `figures/pairwise_distance.png` and move the threshold to the gap in the histogram.
- **Relatedness** (`--relatedness_threshold 0.35`; `relatedness.tsv`, sheet `QC_relatedness`). Clone correction catches identical genotypes. Siblings, parent and offspring, or sister spores of one fruiting body are distinct genotypes, so they pass it, yet share half their genome. Kept together, they inflate drift in their population's SFS as a smaller population would, which can mimic a bottleneck.
  - **How it is measured:** for every pair within a population (after clone correction, on transversions when there are enough):
    - **two diploids:** 2 × the KING-robust within-family kinship (Manichaikul et al. 2010). It needs no allele frequencies and is unaffected by population structure;
    - **a pair with a haploid sample** (KING needs heterozygotes): allele sharing against its expectation for unrelated samples. The expectation is computed on the pair's shared sites, conditional on each sample's genotype class there, from leave-pair-out population frequencies. Lost heterozygous calls (low-coverage or museum specimens) then do not make a sample look related to everyone.
  - **Scale:** 0 unrelated, about 0.5 full sibs, parent-offspring or sister spores, 1 clones, whatever the ploidy. Pairs at or above the threshold are grouped and reported in the Data QC and the report's caveats, linked to any founder event inferred for that population.
  - **Simulated families** (unlinked sites, 20,000 SNPs): full sibs gave 0.50 (KING), haploid sister spores 0.47–0.48, unrelated pairs ≤ 0.05. A design like your Oceania (two fruiting bodies and three sister-spore cultures) flagged exactly the three cultures. The bundled test data (no relatives) flagged nothing.
  - **Limits:**
    - Populations with fewer than 4 samples are not assessed.
    - The allele-sharing estimate assumes most pairs are unrelated.
    - In a strongly bottlenecked population, background relatedness rises (up to 0.28 in the test data's smallest population).
    - Simulated "haploids" made by masking a diploid's heterozygous calls are not corrected for: such calls are not haploid draws.
  - `--remove_relatives` keeps one sample of each group (the one with the least missing data). The default only reports.
- **Mislabel check.** Flags samples genetically closer to another population. These are flagged, not removed; fix the popmap and rerun.
- **PCA** of retained samples.
- **Ploidy check.** Warns when genomes look haploid but were called as diploid.

**3. Final filtering** (`BCFTOOLS_FILTER`). Subset to retained samples, drop sites no longer polymorphic, apply the per-population call rate (`--min_pop_call_rate`), and, only if you set it, a global site-missingness cap (`--max_missing`; off by default, since one cap over all samples would cost every population sites wherever old specimens are missing).

Two VCFs come out:
- **every SNP** for the SFS, GADMA, ψ, the diversity cline, Tajima's D and the old-specimen check. These analyses resample genomic blocks (and GADMA ranks fits by CLAIC), which accounts for linkage, so thinning would only discard data: one SNP per 10 kb leaves at most ~4,700 SNPs on a 47 Mb genome;
- an **LD-thinned** set (`--thin_window 10kb`) for ADMIXTURE, PCA, TreeMix and the clonality test, which assume unlinked SNPs.

`--thin_all` restores the behaviour before 1.14 (the thinned set everywhere).

**4. Clonality / mating system** (`CLONALITY`). Clone correction removes repeated genotypes, but a population that reproduces partly clonally, selfs, or pools isolated groups still violates the random mating that every SFS model assumes. It also distorts the SFS in the same direction as a bottleneck. For each population the pipeline computes the standardised index of association r̄d (Agapow & Burt 2001) on the analysis VCF:
- over all loci, and over pairs of **unlinked** loci only: different contigs, or more than `--clonality_block_bp` (100 kb) apart. Physical linkage raises r̄d in any population; the unlinked version is barely affected by it and is the one that is flagged;
- p-values from permuting each locus among individuals (`--clonality_permutations 199`), and 95% CIs from a block jackknife over linkage blocks;
- **flag:** unlinked r̄d > 0.05 and p ≤ 0.01. With thousands of loci even slight LD is "significant" (≈ 0.003 in the test data), so the size of r̄d, not its p-value, is what matters;
- a flagged population that GADMA also infers to be founded by a bottleneck gets a specific warning: the bottleneck is not established until it holds without the clonal structure.

Tested on simulated data: random mating gave r̄d ≈ 0 (p = 0.6), four clonal lineages gave 0.24 (flagged), and within-contig linkage raised r̄d over all loci but not the unlinked version. Output: `qc/clonality_rbard.tsv`, the `Clonality_rbard` sheet, and a figure in the report.

The cleaned popmap (`popmap.qc.txt`) is used by every downstream step. A site-by-site filter log and all sample QC appear in a **Data QC** section at the top of the report.

> **Haploid fungi:** if your isolates are haploid but were genotyped as diploid (common with GATK defaults), use `--ploidy haploid`. Otherwise every isolate is counted as two identical chromosomes, which doubles your apparent sample size and distorts the SFS. The QC warns you if your data look like this.

### Haploid samples among diploid ones (`ploidy` column, `--sample_ploidy`)

Monokaryotic cultures or single-spore isolates sequenced alongside dikaryotic fruiting bodies are haploid. Called and counted as diploid, each would look fully inbred: two identical chromosomes, extra homozygosity in its population, and a distorted spectrum. Mark them, and leave `--ploidy` at `auto` (or `diploid`) for the rest:
- **reads route:** `ploidy` = `haploid` in the samplesheet (one value per sample; `make_samplesheet.py` takes it from a `ploidy` column of the metadata);
- **VCF route:** `--sample_ploidy sample_ploidy.csv` (`sample,ploidy`; only the haploid samples need listing).

What changes for those samples:
- **Calling:** HaplotypeCaller runs with `--sample-ploidy 1`; GenomicsDBImport and GenotypeGVCFs genotype the mixed cohort together.
- **Genotypes** (`VCF_SITE_FILTER`, or `BCFTOOLS_FILTER` with `--skip_qc`): heterozygous calls become missing and the remaining calls haploid (`0/0` → `0`; bcftools `+setGT`, `+fixploidy`). This also makes diploid-coded calls in an external VCF usable.
- **Counting:** every allele-count analysis (SFS, GADMA, ψ, diversity, f-statistics, TreeMix, old-specimen check) counts each haploid sample as one chromosome; the per-population call rate counts genotyped samples rather than chromosomes.
- **Distances, PCA, clone correction, clonality, ADMIXTURE:** a haploid call is read as the matching homozygous diploid genotype, so all samples share one scale.
- **Genotype QC:** haploid samples have no heterozygotes, so the allele-balance (mixture) check skips them, the ploidy warning ignores them, and their divergence from the reference is per called allele. The sample QC tables gain a `ploidy` column.
- **`MUSEUM_BIAS`:** simulates them as one chromosome each.
- The run log, the methods paragraph and the filter logs list the haploid samples.

## Designs with long-distance (e.g. human-mediated) dispersal

The TDOA location search assumes gradual spread over land. When some populations were reached by jumps (ships, cattle trade, cultivation), separate the questions:

- **Direction between regions:** the pairwise **ψ matrix** is always computed for *all* populations. It does not use geography, so a jump does not invalidate it.
- **Where spread started within a region:** `--origin_pops 'A,B,C,D'` restricts the TDOA search and the diversity cline to populations where gradual spread is plausible.
- **Finer resolution:** `--sample_coords sample_coords.csv` (columns `sample,latitude,longitude`) adds a per-specimen ψ/TDOA within `--origin_pops`, using each specimen's own location instead of population centroids. It needs ≥ `--psi_downsample` chromosomes per specimen, so haploid specimens are skipped.
- **Bottlenecks:** each population's π, θW and **Tajima's D** (projected SFS; validated against tskit) are reported. A recent bottleneck shifts D upward relative to other populations.
- **Museum specimens:** `--transversions_only` drops C↔T and A↔G SNPs, which carry postmortem deamination damage. Run with and without it; conclusions that survive both are robust to damage.

## Polarising with an outgroup genome (no recalling)

An outgroup species does not need to be in your VCF. Give its genome assembly, reads or BAM and the reference your VCF was called against:

```
name,type,file_1,file_2
sister_sp,assembly,/data/sister_species.fasta,
```

```bash
--reference ref.fasta --outgroup_genomes outgroups.csv
```

`OUTGROUP_ALIGN` aligns each outgroup (minimap2 `asm20` for assemblies, which tolerates up to ~20% divergence; `sr` for reads). `ANNOTATE_ANCESTRAL` then reads its base at every ingroup SNP with bcftools mpileup and writes `INFO/AA` wherever the outgroups agree and match REF or ALT. `--ancestral` switches to `aa` automatically. That unfolds the SFS, enables ψ, roots TreeMix, and adds an `ANCESTRAL` pseudo-population to the f-statistics. A single outgroup mislabels some sites. `--ancestral_misid` (default on) has GADMA estimate that share, `p_misid`, together with the demography.
- **The GADMA bug.** Stock GADMA 2.0.3 ignores this setting for the structure models this pipeline fits: the model creates `p_misid` only once `p_misid` exists, so it never does. The pipeline runs GADMA through `bin/gadma_patched.py`, which fixes that one point and changes nothing else. GADMA's engines and code generators already handle the parameter.
- **What the fix changes.** On a simulated spectrum with 8% misassigned SNPs, patched GADMA estimated `p_misid` = 0.081 and the split time to within 3%. Stock GADMA, with the same setting, put the split at half its true time, with a log-likelihood 2,230 units worse.
- **After GADMA.** Residuals, Godambe CIs (`p_misid` gets its own interval), refits and founder tests apply GADMA's `p_misid` to the model and use the unfolded spectrum. The value is read from the model code GADMA writes beside each demes graph. Museum-bias simulations are polarised without error and need no `p_misid`. If a fit has the parameter but its value can't be read, those steps fold the spectrum instead.
- **Older results.** Fits made by stock GADMA (before 1.25.0) have no `p_misid`. The report says so, and those steps use the unfolded spectrum without it. Checkpoints of such fits are not reused, because the patch is part of the fingerprint of fits that ask for misidentification.

The *polarization check* (see *Goodness of fit*) reports the fitted share and any misassignment left on top of it. The Data QC section and the `Ancestral_alleles` sheet report how many SNPs were polarised per outgroup. A high third-allele rate means the outgroup is too divergent to align well.

## Running with containers

Separate images keep pinned toolchains apart (GADMA needs numpy < 2, which conflicts with newer libraries): python, gadma, tools, and calling (only for `--input`).

### Singularity / Apptainer (no Docker needed)

```bash
bash containers/build_singularity.sh images/            # or name the ones you need: ... images/ python gadma tools
nextflow run . -profile singularity \
    --python_container images/demorigin-python-1.22.0.sif --gadma_container images/demorigin-gadma-1.22.0.sif \
    --tools_container images/demorigin-tools-1.22.0.sif --calling_container images/demorigin-calling-1.22.0.sif ...
```

- The images are built from the definition files `containers/demorigin-*.def`, which use the same environment recipes as the Dockerfiles. Docker is not involved at any point.
- The build needs internet and the right to build without root: unprivileged user namespaces (the Apptainer ≥ 1.1 default) or `--fakeroot`. The script tries a plain build first, then `--fakeroot`.
- If the login node refuses both, try a compute node, ask your admins about fakeroot, build on another Linux machine and copy the `.sif` files over, or use `-profile conda`, which needs no images.
- `scripts/demorigin_setup.py` writes `build_containers.sh` with these commands and puts the image paths in `params.json`. Use `-profile apptainer` when the cluster has only the `apptainer` command (the setup script switches automatically).
- bcftools-only steps pull their biocontainer image themselves, into `singularity.cacheDir`.
- **CPU counts inside containers.** GADMA, its CIs, the CI refits and `MUSEUM_BIAS` read their CPU count from `DEMORIGIN_CPUS`, which is set outside the container. `nextflow.config` passes it into Docker, Singularity and Apptainer (`envWhitelist`). Before 1.21.1 it did not, so under containers these steps ran on 1 CPU: GADMA's repeats ran one after another, and the bootstrap refits serially. Check a refit log for `bootstrap refits: 20 spectra on N CPUs`.

### Docker

```bash
docker build -f containers/Dockerfile       -t demorigin-python:1.22.0 containers/
docker build -f containers/Dockerfile.gadma -t demorigin-gadma:1.22.0  containers/
docker build -f containers/Dockerfile.tools -t demorigin-tools:1.22.0  containers/
docker build -f containers/Dockerfile.calling -t demorigin-calling:1.22.0 containers/   # only for --input
nextflow run . -profile docker --python_container demorigin-python:1.22.0 \
    --gadma_container demorigin-gadma:1.22.0 --tools_container demorigin-tools:1.22.0 ...
# with --input, add: --calling_container demorigin-calling:1.22.0
```

Rebuild the images when you update the pipeline: the GADMA image needs msprime and tskit for `MUSEUM_BIAS` (since 1.14), and an older image fails there. `scripts/demorigin_setup.py` writes `build_containers.sh` with the current tags.

`-profile wave` builds the images automatically (it needs Docker), and `-profile conda` uses the per-module environments. The GADMA environment compiles dadi from source (PyPI has no Linux wheel), so with `-profile conda` a C compiler must be on the PATH (`module load gcc` on most clusters); the images include one. Under docker or singularity the pipeline stops if an image is missing, rather than silently running host software.

## Model choice, convergence and units

- **CLAIC is used only for converged fits.** Its penalty term, tr(J H⁻¹), is meaningful only at a likelihood optimum. If any fit in a comparison has not converged, the ranking falls back to GADMA's AIC and the report says so.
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

  Otherwise the summary has one **NOT INTERPRETED** line for the set, giving the reasons. The tables keep the raw fit output, marked: `topology_ranking.tsv` (`status`, `repeats_agree`), `model_tests.tsv` (`support_for_best`: unresolved), `split_timeline.tsv` and `lineage_dates.tsv` (`interpreted`). The cross-set checks use the converged sets only. Defaults are sized for this: `--gadma_repeats 10`, `--gadma_stuck_generations 200` (GADMA's own default is 100) and `--ci_refit_maxiter 200`. These cost more CPU than earlier versions: a GADMA job uses 10 CPUs, and the refits take hours per set.
- **Extra repeats until they agree.** When fewer than `--min_repeats_agree` repeats reach the best log-likelihood, the GADMA step runs another batch of `--gadma_repeats` repeats with the same settings and fresh random starts, and merges it in. It stops once enough agree or at `--gadma_max_repeats` (30; set it to `--gadma_repeats` to turn this off). Each batch has its own checkpoint, so a killed task resumes the batch it was in; finished batches are reused. The merged folder looks like one GADMA run (numbered repeats, result tables listing all of them, the best model overall); `batches.tsv` lists the batches and each batch's log is kept as `GADMA_batch<k>.log`. Batches run one after another in one task, so allow for up to `--gadma_max_repeats / --gadma_repeats` times the time of one run.
- **CLAIC in the ranking table** is shown only where it is valid (a converged fit with a positive Godambe penalty; `claic_valid`, `claic_penalty`). `n_parameters` counts the model's parameters; `n_parameters_estimable` leaves out those at a constraint, which the Godambe step cannot estimate. Fits of one structure (say 2,1,1) differ in parameter count because GADMA chooses each epoch's size dynamics (constant: one size; linear or exponential: two) and a migration rate estimated as 0 drops out of the exported model; `model_shape` lists both for every fit.
- **Founder tests.** A founding size alone is a parameter value. With `--founder_tests` (default, in the CI refit step) every population whose size changes after it splits off is tested: the best model is refitted with that population at one size since the split (every other parameter free), and the two fits are compared by a likelihood-ratio test adjusted for linked SNPs (Coffman et al. 2016; `moments.Godambe.LRT_adjust` on the block-bootstrap spectra; chi-square, 1 df). The result fills `support_for_best` of the founder rows in `model_tests.tsv` (`lrt_p`, `lrt_D_adjusted`) and the founder lines of the summary. `present_vs_source` (founding size × growth) is identified even where the founding size and growth trade off along a ridge, and `at_bound` flags founding sizes at GADMA's size bounds (0.01 or 100 × the source).
- **Units, and comparing times across population sets.** Each population set's SFS keeps a different share of the genome: its projection drops sites with too few calls in *its* populations, and polarisation drops sites without an outgroup call. `BUILD_SFS` records that share as `site_fraction`, and GADMA is given an effective length of L × `site_fraction` for that fit. All sets then share one time scale:
  - **absolute**: `--mutation_rate` + `--callable_length`, the genome-wide callable bp (variant and invariant) passing the same site filters as the VCF. Times are in generations, sizes in individuals.
  - **relative** (no mutation rate; the default): μ × L is fixed at 1. Times are not absolute, but a split at 2,000 in one set is older than a split at 1,000 in another. Multiply by 1 / (μ × L_callable) once you have estimates.
  - **fixed** (legacy): `--mutation_rate` + `--sequence_length` gives every set the same L, so times are **not** comparable across sets. The report says so.

  The report has a **divergence-time table** with one row per population pair per set, using CIs where available. Pairs fitted in more than one set (for example Asia–USA in run A and run B) are checked for CI overlap.

## Pilot run (do this before the full runs)

```bash
nextflow run demorigin -profile docker -params-file params_A_asia_direction.yaml --pilot --max_cpus 6 --outdir pilot
```

`--pilot` fits only the first population set, in the order given (the first label is the ancestral lineage). It fits that one topology with the `1,2,2` model and migration, at your real settings: `--gadma_repeats`, default GADMA iterations and `--n_bootstrap`. Origin, structure and sensitivity steps are skipped. The report opens with a **Pilot run** section giving:
- wall-clock GADMA runtime and the CPUs used. Give GADMA at least as many CPUs as repeats, otherwise the repeats run in batches;
- how many repeats reached the best log-likelihood, within max(1, 0.1% of |logL|), the same criterion as the "repeats at best" column of the ranking table. If fewer than max(2, ⅓ of the repeats) did, increase `--gadma_repeats`;
- whether the Godambe check finds a true optimum, whether parameters hit bounds, and whether there are enough bootstrap spectra;
- the projected CPU-hours and wall time for the full run, from the number of fits it would make (sets × topologies × models);
- a **convergence plot**: each repeat's best log-likelihood so far against time. Repeats that level off at the same value have converged. A repeat that levels off lower is stuck in a worse optimum. A repeat still climbing at the end was stopped too early;
- a **stopping-rule suggestion**: the longest pause (in GA generations) after which any repeat still found a ≥ 1 logL improvement. Setting `--gadma_stuck_generations` to about 1.25× that pause stops stalled stages sooner without cutting off an improvement. If a repeat was still improving at the end, the report says to keep GADMA's default (100) instead.

Look at `tables/demorigin_results.xlsx → Pilot_summary`.

## Long runs: checkpoints, retries and the cluster

A GADMA fit can take a day or more, so every fit is **checkpointed**:
- Every `--gadma_checkpoint_minutes` (15), the GADMA state is copied to `--gadma_checkpoint_dir` (default `<outdir>/gadma_checkpoints/<fit>`). This must be a local or shared disk; object-store outdirs (S3/GCS) are skipped.
- If the job is killed (time limit, pre-emption, node failure, a restarted machine), Nextflow retries it up to `--gadma_max_retries` (3) times. Each retry continues from the checkpoint with GADMA's own resume. The same applies when you rerun the whole pipeline with `-resume`.
- A checkpoint is reused only when the parameter file, spectrum and GADMA version are unchanged. It is never overwritten by a copy with fewer saved optimisation states.
- **Convergence history survives resumes.** GADMA restarts its per-repeat logs on resume, so before each resume the logs held by the checkpoint are archived. They end up in `<fit>_gadma/resume_history/`, and the convergence plots and stopping-rule suggestion use the whole run. Dotted lines in the plot mark the resumes.
- **Expensive steps are not rerun needlessly.**
  - CPU counts reach GADMA, GADMA_CI and the refit through the environment, not the script, so changing `--max_cpus` does not invalidate them under `-resume`.
  - GADMA_CI reads only GADMA's exported model files and compares them by content, so editing or upgrading the summary/report code, or reusing a finished fit, does not rerun the CIs.
  - **Finished fits are kept** (`--gadma_keep_finished`, default true) in the checkpoint directory, keyed by the same fingerprint, and so are finished fallback refits (`gadma_checkpoints/ci_refit/`, keyed by model, spectra and settings). When Nextflow's own cache is lost (cleaned work directory, a new pipeline version that changes the task script), a rerun with identical inputs copies these back in seconds. Delete `gadma_checkpoints/` to force refits. The `GADMA_runs` sheet records reused results.
- The runtime reported is cumulative over all attempts. The `GADMA_runs` sheet records how many resumes each fit needed.
- Tested on a real GADMA run killed after 2 minutes: the retry restored the saved states (first evaluation −364 instead of −19,500 for a fresh start) and finished normally.

On a SLURM cluster every fit becomes its own job, so the fits run in parallel:

```bash
cat > cluster.config <<'EOF'
params {
    slurm_queue   = 'long'              // partition
    slurm_options = '--account=mylab'   // extra sbatch options
    max_cpus = 6; max_memory = '32.GB'; max_time = '7.d'
}
EOF
nextflow run demorigin -profile slurm,singularity -c cluster.config \
    -params-file params_A_asia_direction.yaml --outdir results/A -resume
```

Put `slurm_options` in a config or params file, as shown, rather than on the command line: a value that starts with `--` is read as a separate option.

**Nextflow 26.04 and later** read command-line values as text with their new syntax parser: `--max_cpus 4` arrives as `"4"`, and `--pilot false` would count as true. The pipeline stops with a message naming such options. Either run with `NXF_SYNTAX_PARSER=v1`, as the scripts written by `demorigin_setup.py` do, or put numbers and true/false in the params file (JSON or YAML keeps their type). Text options such as `--outdir` are unaffected.

**Several partitions (tiered by job length).** `conf/slurm_tiered.config` sends each job to a partition by how long it runs and moves a job killed for time or memory up one tier on retry, with more memory and time. Name your cluster's three partitions and the hours each may run:

| Tier | Jobs | Default (Clark University) |
|---|---|---|
| short | everything by default: read processing, calling, QC, SFS, structure, origin, report | `day-long-cpu`, 23 h |
| long | every GADMA fit, the CI bootstrap refits, the museum-bias refit; first retry of short jobs | `week-long-cpu`, 143 h |
| unlimited | the Nextflow head job (2 CPUs); later retries of everything | `bio`, 1440 h |

```bash
sinfo -o "%P %l %m %c"      # your partitions: time limit, MB and CPUs per node
nextflow run demorigin -profile singularity -c conf/slurm_tiered.config -params-file params.json \
    --slurm_queues 'short,long,unlimited' --slurm_hours '11,47,720' -resume
```

- Set each tier's hours just under its partition's limit so SLURM accepts the request. A single-partition cluster can use the same name three times.
- It sets CPUs, memory and time per job, and the per-task ceilings (`max_cpus` 62, `max_memory` 1000 GB, `max_time` 90 d). Edit `resourceLimits` and these ceilings for your nodes, and keep `max_*` out of the params file, which would override them.
- Jobs outside the unlimited tier ask for at most 120 GB, to fit a 128 GB node. Jobs ask for at most 62 CPUs, leaving room for the head job within a 64-core per-user limit.
- GADMA fits checkpoint, so a fit stopped at the long tier's limit resumes on the unlimited one rather than restarting. They keep `--gadma_max_retries` retries (default 3).
- Exit codes 175–177 are also retried, as well as 104 and 130–145.
- The setup script writes all of this when you choose the `tiered` scheme: it asks for the three partitions and their hours, copies the file to the run folder, writes a `demorigin.config` that includes it with your values, and puts the head job on the unlimited partition. It offers the scheme by default when `sinfo` lists Clark's three partitions. `conf/clark_slurm.config` still works and now just includes the tiered file.

Run Nextflow itself inside `screen`/`tmux` or a small long-running job. GADMA jobs ask for `--gadma_repeats` CPUs each. Set `--max_time` to your partition's limit: with checkpoints, a fit longer than the limit simply continues in its next attempt.

**Stopping rules:** `--gadma_stuck_generations` (GADMA default 100), `--gadma_global_maxiter` and `--gadma_local_maxiter` are passed to GADMA. Take them from the pilot's suggestion rather than guessing.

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

### Which rate dates the splits: the default rate and the temporal signal

**No `--mutation_rate`?** GADMA then fits with `--mutation_rate_default` (2.0 × 10⁻⁸ per site per generation) and the dates use `--mutation_rate_default_range` (3.6 × 10⁻⁹ to 4.1 × 10⁻⁸). The point value is the only direct per-generation estimate for a mushroom-forming fungus, from parent-offspring sequencing of *Schizophyllum commune* (Baranova et al. 2015, 95% CI 1.1–4.1 × 10⁻⁸). The upper end of the range is that CI's upper bound. The lower end is the only per-year estimate in the class, 7.25 × 10⁻⁹ per site per year for the fairy-ring mushroom *Marasmius oreades* (Hiltunen et al. 2019), over a 0.5-year generation: a lineage that mutates per year as slowly as *Marasmius* and fruits twice a year. Applying a per-year rate to *Psilocybe* is the pipeline's assumption, not a published result. The range does not cover long-lived wild mycelia: at the 10-year generation Hiltunen et al. assume, *Marasmius* reaches 7.25 × 10⁻⁸ per generation. No rate has been measured in *Psilocybe*. Give `--mutation_rate` (and a range) to use your own; `--mutation_rate_default 0` restores relative units.

**Temporal signal (`TEMPORAL_SIGNAL`, with `--sample_years` and an outgroup).** If the specimens span enough years, the later ones carry more derived alleles, and the slope of that increase on collection year is a substitution rate per site per year. This is root-to-tip regression, as in TempEst (Rambaut et al. 2016).
- **What is measured.** For each specimen, the share of derived alleles at polarised **transversion** SNPs it is called at; post-mortem damage would add false C→T/G→A derived alleles to old specimens. The rate is the slope × polarised SNPs ÷ (callable bp × share of sites with the ancestral state known). Only SNPs that pass the rules defining the callable length are counted (`--min_pop_call_rate` in every ingroup population, `--max_missing`), so the numerator and denominator describe the same sites.
- **Tests.** A 95% block-bootstrap interval for the slope (`--temporal_block_bp`, 1 Mb). Date randomisation over all specimens, and within populations (the refined ones with `--population_refinement`), so a population difference that lines up with collection years cannot pose as a clock. At least `--temporal_min_span` (20) years are needed.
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

- **Mixed or contaminated samples.** At a true heterozygote of a single dikaryon the reads split roughly 50:50 (binomial). A packet holding several fruiting bodies, or DNA carried over from another specimen, adds calls where the second genotype contributes a minority of reads. The pipeline counts each sample's hets whose minor allele has < 30% of the reads (hets with ≥ `--ab_min_depth` 10 reads) and subtracts the binomial expectation at the same depths. The excess is measured **per callable bp**, because genotyping errors occur at a roughly constant rate per bp. The *share* of lopsided hets also rises when a sample simply has few true hets, so a share-based test would flag clean samples from bottlenecked populations; in the test data it flagged one. A sample is flagged when its excess per bp is a robust outlier in the cohort (> median + 4 scaled MADs) and its lopsided share is at least `--ab_max_excess` (0.05) above expectation. Such a sample is not caught by missingness or clone checks, but it adds false heterozygotes and false shared alleles, which push it toward the populations it is mixed with. Leave flagged samples out of `--popmap` unless the mixture is understood.
- **Reference bias.** Reads carrying non-reference alleles map worse, more so for divergent lineages and short historical reads. The populations furthest from the reference genome then look less diverse, which can pull the diversity cline and ψ toward the reference's own population. The check correlates, across modern ingroup samples, each sample's divergence from the reference (alt alleles per callable bp) with:
  - its reference-allele share at heterozygotes (0.5 without bias);
  - its missingness;
  - its mapping rate.

  It uses Spearman ρ with permutation p-values, and leaves old specimens out because they differ for other reasons. A trend of |ρ| ≥ 0.5 at p ≤ 0.01 is reported. If an origin estimate's nearest population is also the population closest to the reference, the report says the agreement may be partly artefactual.
- **Diversity per callable bp.** Per-population π summed over SNPs and divided by the population's callable bp (with `--input`). Unlike per-SNP heterozygosity, this counts invariant sites, so it is comparable between populations with different coverage. The report flags when it orders populations differently from the cline's per-SNP measure.

**Acting on it.**
- **`--exclude_mixed`:** the mixture check also runs inside the sample QC, before the final filter (`MIXTURE_QC`, on per-sample callable bp from the GVCFs). With this option, flagged samples are left out of every analysis of the same run: SFS, ψ, cline and GADMA. The report lists them. Default: report only. The later genotype QC reuses these flags instead of repeating the test: its cohort statistics would change once flagged samples are gone and could flag others that stayed in.
- **Cline statistic:** with `--input`, the **diversity cline is fitted on π per callable bp** whenever every cline population has it, otherwise on per-SNP heterozygosity. The report and figure say which was used.
- **How well the cline places the origin.** With 3–5 populations, some grid point usually gives a strong r, so r alone overstates the evidence. The cline therefore reports three checks (`diversity_summary.json`, `origin_uncertainty`):
  - a **permutation test**: diversity values shuffled among the populations, all orderings up to 6 populations, otherwise 999. p is the share of orderings at least as strong as observed; with 5 populations the smallest possible p is 1/120;
  - a **block bootstrap** over genomic blocks (`--psi_block_bp`): how far the origin moves, and how often it stays nearest the same population;
  - **leave-one-population-out**: how far the origin moves when each population is dropped.

  The report marks the cline origin as weak evidence when p > 0.05, when bootstrap support for the nearest population is below 70%, or when dropping one population moves the origin more than 2,000 km.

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

`BUILD_SFS` writes `--n_bootstrap` spectra by resampling genomic blocks of `--bootstrap_block_bp` (aim for ≥ 50 blocks genome-wide). These are used for GADMA's CLAIC when SNPs are linked, and by `GADMA_CI` for **Godambe 95% confidence intervals** (Coffman et al. 2016) on every split time, size and migration rate of each best model. CIs come from the exported demes graph, so they work for any model structure. The ancestral size is the fixed reference. A CI wider than 10-fold flags a parameter the data cannot pin down. CIs are computed on folded spectra only when the fit has a misidentification parameter (never with GADMA 2.0.3's structure models). Model evaluations run in parallel over the task's CPUs.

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
- **Relatives** (sister-spore cultures, related fruiting bodies) form tight clades of their own. That does not add lineages unless they split the region.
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

## Refining the populations for the next run

An SFS model treats each population as one randomly mating group. A region holding several separately introduced lineages, or related samples, breaks that: the pooled spectrum fits no single-population history, and it pulls ψ/TDOA toward itself. After a run, `scripts/refine_populations.py` turns its introductions and QC into population changes for the next run:

```bash
python scripts/refine_populations.py --results results --popmap popmap.txt --pop-coords pop_coords.csv \
    --sample-coords sample_coords.csv --outgroup Outgroup --out refined/refined
nextflow run demorigin ... --population_refinement refined/refined_samples.tsv \
    --pop_coords refined/refined_pop_coords.csv --remove_relatives --pop_sets auto
```

- **Split:** a region with at least `--split-evidence` (moderate, ≥ 70% bootstrap; or strong, ≥ 95%) for more than one lineage becomes its lineages, `<region>_L1`, `_L2`, … (the labels of *Dating each introduction*). `--keep-regions` never splits a region.
- **Left out of the models:** lineages or regions with fewer than `--min-samples` (3) samples, counting each group of related samples once (as `--remove_relatives` will keep one; `--no-remove-relatives` counts them all), and regions named in `--drop-regions`.
- **Coordinates:** a new lineage is placed at the centre of its specimens with `--sample-coords`, otherwise at its region's coordinates (flagged: ψ/TDOA cannot separate populations at one point).
- **Outputs:** `_samples.tsv` (one row per sample: original and new population, action, reason), `_populations.tsv`, `_pop_coords.csv`, `_popmap.txt`, and `.md`, a readable account of every change with the options for the next run.

With `--population_refinement`, **GADMA, ψ/TDOA and the diversity cline use the refined populations**. QC, structure, the introductions and the old-specimen analyses keep the original regions, so the introductions of the dropped samples are still reported. The run stops if `--pop_sets` or `--origin_pops` name a population that no longer exists, or if `--pop_coords` lacks a refined one. The report lists every change: a caveat in the summary, a *Population changes in this run* section (with the related samples the QC removed), `report/population_refinement.tsv` and the sheet `Population_refinement`. On the reads route the cline still uses diversity per callable bp: each refined population's per-site diversity, summed over the VCF's SNPs, is divided by the callable length of its original region (callable bp are counted per original population; a subset of a region's samples is callable at least wherever the region is).

## Population structure

- **f-statistics** (`STRUCTURE_FSTATS`): admixture f3 (z < −3 = admixed), outgroup f3 (shared drift), and f4/D for every quartet, with outgroup-rooted readings ("X closer to Y"). SEs come from a block jackknife.
- **ADMIXTURE** for K = 1..`--admixture_kmax`, with cross-validation, on the LD-thinned SNPs. The outgroup is excluded, along with SNPs that are then uncalled or invariant in every ingroup sample (ADMIXTURE stops on a SNP with no genotypes).
- **TreeMix** for m = 0..`--treemix_max_m` migration edges, rooted on the outgroup, with jackknife SEs. The reported model is the smallest m explaining ≥ 99.8% of the variance.

## Quick start

### Guided setup (recommended for a first run)

```bash
python3 scripts/demorigin_setup.py            # checks the software, asks about your data, writes ./demorigin_run/
bash demorigin_run/test_setup.sh             # optional: a short run on the bundled test data
bash demorigin_run/run_demorigin.sh          # or: sbatch demorigin_run/submit_slurm.sh
```

The setup script needs only Python 3.8+. It:
1. **Checks the machine:** Java 17+, Nextflow 24.04+, conda/mamba, Docker, Singularity/Apptainer, SLURM, CPUs, memory and free disk, with an install hint for anything missing (`--check` does only this).
2. **Asks about the run:** VCF or reads; the metadata table (it builds the samplesheet or popmap and the coordinates from it, see below); outgroup; ploidy; population sets; mutation rate, generation time and callable length; which populations to analyse and any samples to leave out; software profile; local or SLURM (one partition, or three tiered partitions you name); resource caps; output and work folders. Defaults are shown in brackets.
3. **Checks the inputs against each other:** every ingroup population has coordinates; the outgroup and `--pop_sets` names exist; the samplesheet passes the pipeline's own rules; popmap names are in the VCF.
4. **Writes a run folder:**
   - `params.json` (every choice; edit and re-run);
   - `demorigin.config` (executor, caps, cache folders);
   - `run_demorigin.sh` (resumes on re-run; extra options pass through, e.g. `bash run_demorigin.sh --pilot --outdir pilot`);
   - `submit_slurm.sh` (head job), `build_containers.sh` (docker/singularity/apptainer images) and `test_setup.sh`;
   - `answers.json`, which `--answers answers.json -y` replays without questions (e.g. on the cluster after testing on a laptop).

### Building the samplesheet or popmap from a metadata table

`scripts/make_samplesheet.py` turns one spreadsheet row per specimen (sample, population, and optionally year or collection date, is_historical, latitude, longitude, library) into the pipeline's inputs. Column names are matched loosely (`Specimen ID`, `Pop`, `Collection date`, `Lat`…); name others with `--sample-col`, `--pop-col` or `--year-col`.

```bash
# reads route: find FASTQ/BAM/CRAM/GVCF files and write the samplesheet (.tsv or .csv)
python3 scripts/make_samplesheet.py reads --reads raw_reads/ --metadata specimens.csv \
    --out samplesheet.tsv --pop-coords pop_coords.csv --sample-coords sample_coords.csv

# VCF route: popmap + sample_years from the VCF's sample names
python3 scripts/make_samplesheet.py vcf --vcf calls.vcf.gz --metadata specimens.csv \
    --popmap popmap.txt --sample-years sample_years.csv --pop-coords pop_coords.csv

# check an existing samplesheet the way the pipeline will
python3 scripts/make_samplesheet.py check samplesheet.tsv
```

How files are matched to samples:
- **Sample names.** A file belongs to the metadata sample its name equals or starts with, followed by `_`, `.` or `-`. `PC12_S3_L001_R1_001.fastq.gz` goes to `PC12`, never to `PC1`; case is ignored as a last resort. `--sample-regex` overrides this.
- **Read pairs.** Mates are paired from `_R1/_R2`, `_1/_2` or `.1/.2`. Each lane or file becomes its own row, and the pipeline merges them.
- **Libraries.** By default all of a sample's files are one library. `--library-regex 'lib[A-Za-z0-9]+'` (or a `library` column) separates libraries for duplicate marking.
- **Dates and names.** The 4-digit year is taken from collection dates. Names with spaces or other characters are changed to `_` (reported).
- **Coordinates.** Population coordinates are the mean of the specimens' positions.

Everything left out is listed: unmatched files, specimens without files, read 2 without read 1. The table is not written while errors remain (`--force` overrides).

### Running directly

```bash
nextflow run demorigin/ -profile conda \
    --vcf raw_calls.vcf.gz \
    --popmap popmap.txt \
    --ploidy haploid \
    --pop_coords coords.csv \
    --ancestral outgroup --outgroup_pop OUTGROUP \
    --pop_sets 'PopA,PopB,PopC;PopA,PopD,PopE' \
    --outdir results
```

Profiles: `conda`/`mamba`, `wave` (builds containers from the module conda envs), or `docker`/`singularity` with `--python_container` built from `containers/Dockerfile`. bcftools uses its biocontainer in all container profiles.

Test on simulated data (5-population serial-founder transect + outgroup):

```bash
python tests/simulate_range_expansion.py --outdir tests/data   # needs msprime, demes
python tests/make_raw_test_vcf.py tests/data                    # adds annotations + planted QC problems
nextflow run . -profile test,conda --outdir results_test
```

Test the variant-calling route (3 populations × 4 simulated samples from reads, two of them damaged historical specimens, one on two lanes):

```bash
python tests/make_reads_test.py tests/data/calling                # needs msprime (data are bundled)
nextflow run . -profile test_calling,conda --outdir results_test_calling
```

## Inputs

**`--vcf`** — raw multi-sample VCF straight from your variant caller (plain or bgzipped). Indels, multiallelic sites and low-quality calls are handled by QC. Haploid and diploid GTs both work; set `--ploidy haploid` for haploid organisms.

**Sample QC and old specimens.** With collection years (`--sample_years`, or the samplesheet `year` column), the sample-QC table gets a `year` column. Specimens older than `--old_sample_year` that the QC removes (missingness, clones…) are listed among the report's caveats, since the temporal signal rests on them.

**`--input`** + **`--reference`** — instead of `--vcf`: a samplesheet (`.csv` or `.tsv`; `scripts/make_samplesheet.py` writes one) of FASTQ/BAM files to map and genotype first (see *Starting from reads* above). `--popmap` is then optional.

**`--popmap`** — whitespace-separated, no header (GADMA format):
```
sample_01  PopA
sample_02  PopA
og_01      OUTGROUP
```

**`--pop_coords`** — CSV with a header (or put the coordinates in a `--populations` table instead):
```
population,latitude,longitude
PopA,42.36,-71.06
```

## Key parameters

| Parameter | Default | Notes |
|---|---|---|
| `--input` | – | Samplesheet for GATK4 calling from reads/BAMs (needs `--reference`) instead of `--vcf` |
| `--populations` | all | Populations to analyse: `'A,B,C'`, a file of names, or a populations table (see *Adapting to your data*) |
| `--exclude_samples` | – | Samples to leave out: `'S1,S2'` or a file, one name per line |
| `--min_read_length`, `--historical_min_read_length` | 36, 30 | fastp minimum lengths |
| `--damage_mask_bp`, `--damage_mask_threshold`, `--damage_mask_max` | auto, 0.01, 10 | Read-end masking before calling: per-sample damage tail (auto) or a fixed count for historical samples (0 = off) |
| `--exclude_mixed` | false | Leave flagged mixed/contaminated samples out of this run's analyses |
| `--ab_min_depth`, `--ab_max_excess`, `--skip_genotype_qc` | 10, 0.05, false | Genotype QC: mixed/contaminated samples, reference bias |
| `--hc_min_base_quality`, `--hc_min_mapq` | 20, 20 | HaplotypeCaller thresholds (`--hc_extra_args`, `--genotype_extra_args`, `--fastp_extra_args` pass further options) |
| `--min_mapping_rate`, `--min_mean_depth` | 0.5, 5 | Mapping QC flags |
| `--save_gvcf`, `--save_alignments` | true, false | Publish per-sample GVCFs / duplicate-marked BAMs |
| `--reference`, `--outgroup_genomes` | – | Reference for `--input`; outgroup assemblies/reads/BAMs → INFO/AA (see above) |
| `--n_bootstrap`, `--bootstrap_block_bp` | 100, 500 kb | Block bootstrap for CLAIC + CIs |
| `--admixture_kmax`, `--treemix_max_m` | 6, 3 | Structure analyses (`--skip_structure` to omit) |
| `--introductions_bootstrap`, `--skip_introductions` | 100, false | Sample tree and per-sample sources: separate lineages (introductions) per region |
| `--lineage_dating`, `--lineage_min_samples`, `--lineage_structure` | true, 3, `1,2` | Date each lineage of a region holding several: two-population GADMA fit against its source, plus the oldest-specimen bound |
| `--min_pop_call_rate` | 0.5 | Each population must have this fraction of its samples called at a site (replaces the global missingness filter) |
| `--ancestral` | auto | `outgroup`, `aa` (INFO/AA), `ref`, `none`. `none` → folded SFS and ψ skipped |
| `--outgroup_pop` | – | popmap population used for polarisation; excluded from all analyses |
| `--pop_sets` | all pops if ≤ 3 | `A,B,C;A,D,E`, or `auto`: trios chosen so every pair of populations is fitted together at least once, with overlapping trios for the cross-set checks (4 trios for 5 populations). Required when you have > 3 populations |
| `--topologies` | `all` | `fixed` runs only the order given |
| `--projections` | auto | e.g. `20,20,16` (chromosomes); auto maximises sample size × site retention per population |
| `--transversions_only` | false | Remove transitions (DNA damage in historical specimens) |
| `--origin_pops` | all | Populations used for the TDOA origin search and diversity cline |
| `--sample_coords` | – | Per-specimen ψ/TDOA within `--origin_pops` |
| `--model_structures`, `--test_migration` | –, false | Compare GADMA structures / migration by CLAIC (see above) |
| `--sample_years`, `--old_sample_year`, `--exclude_before` | –, 1950, – | Old-specimen sensitivity analysis / exclusion |
| `--ploidy` | `auto` | `haploid` for haploid organisms (even if called as diploid) |
| `--sample_ploidy` | – | `sample,ploidy` table marking haploid samples among diploid ones (reads route: samplesheet `ploidy` column) |
| `--skip_qc` | false | true only if the VCF is already filtered |
| `--max_sample_missing`, `--clone_threshold` | 0.5, 0.005 | sample QC; see above |
| `--max_sample_missing_old` | – | looser missingness cap for specimens collected before `--old_sample_year` |
| `--relatedness_threshold`, `--remove_relatives` | 0.35, false | flag (and optionally thin) related samples within populations; see above |
| `--museum_bias_refit` | times | `MUSEUM_BIAS` refits the times only, or `all` parameters |
| `--thin_window` | `10kb` | LD-thinned SNP set for ADMIXTURE, PCA, TreeMix and clonality. The SFS uses every SNP, so GADMA is told the SNPs are linked and ranks its models by CLAIC from the block-bootstrap spectra (`--linked_snps` overrides). With `--thin_all` the thinned set goes into the SFS too, and GADMA treats it as unlinked (AIC). Topology ranking uses the Godambe CLAIC either way when fits converge |
| `--initial_structure` / `--final_structure` | `1,1,1` / `2,1,1` | GADMA model structure |
| `--mutation_rate_range`, `--generation_time_range`, `--sampling_year`, `--dating_threshold_year` | –, –, median collection year, – | Date splits with rate uncertainty and, optionally, compare them with a threshold year (see *Dating the splits*) |
| `--mutation_rate_default`, `--mutation_rate_default_range` | 2.0e-8, '3.6e-9,4.1e-8' | Rate (and range) used without `--mutation_rate` (*S. commune*, Baranova et al. 2015); `0` = relative units |
| `--temporal_old_min_depth` | – | Depth floor for old specimens' genotypes in the temporal test |
| `--temporal_signal`, `--dating_rate` | true, auto | Rate per year from collection years; which rate dates the splits (auto / temporal / given) |
| `--optical_duplicate_distance` | 100 | 2500 for patterned flowcells (NovaSeq, HiSeq X/4000); only changes the optical/PCR split in the duplicate metrics |
| `--damage_mask_mode` | aware | `aware`: only T on C (5′) / A on G (3′) get quality 0; `symmetric`: every read at ref C/T (5′) / G/A (3′), the same for both alleles; `all`: the whole tail |
| `--scale_length_by_site_filters` | false | Absolute units: also scale the callable length by the share of SNPs the QUAL/GATK hard filters keep |
| `--mutation_rate`, `--callable_length`, `--generation_time` | – | Absolute units. `callable_length` is the genome-wide callable bp; each fit uses it × its SFS's site fraction, so times are comparable across sets. On the command line write the rate as `0.00000001`: `1e-8` is read as text and fails validation (in a params YAML, `1.0e-8` is fine) |
| `--sequence_length` | – | Legacy: one fixed L for every set (times not comparable across sets) |
| `--gadma_checkpoint_dir`, `--gadma_checkpoint_minutes`, `--gadma_max_retries` | `<outdir>/gadma_checkpoints`, 15, 3 | Checkpoint / resume of long GADMA fits (see above) |
| `--gadma_keep_finished` | true | Keep finished fits; a rerun with identical inputs reuses them |
| `--ci_refit`, `--ci_refit_bootstraps`, `--ci_refit_maxiter` | true, 20, 200 | Fallback CIs for each set's best model when Godambe fails |
| `--skip_clonality`, `--clonality_block_bp`, `--clonality_permutations`, `--clonality_max_missing` | false, 100000, 199, 0.2 | Multilocus LD (r̄d) per population |
| `--gadma_stuck_generations`, `--gadma_global_maxiter`, `--gadma_local_maxiter` | 200, GADMA defaults | Stopping rules (GADMA's own stuck default is 100); the pilot suggests a value |
| `-profile slurm` + `--slurm_queue`, `--slurm_options`, `--slurm_queue_size` | –, –, 50 | One SLURM job per fit |
| `-c conf/slurm_tiered.config` + `--slurm_queues`, `--slurm_hours` | Clark's partitions | Three partitions by job length, moving up on retry (see *Long runs: checkpoints, retries and the cluster*) |
| `--pilot` | false | One set × one topology × 1,2,2 model at real settings: runtime and convergence (see above) |
| `--gadma_repeats` | 10 | Also sets cpus for each GADMA task |
| `--min_repeats_agree` | 3 | Independent repeats that must reach the best logL before a fit is interpreted |
| `--gadma_max_repeats` | 30 | While fewer agree, more batches of `--gadma_repeats` up to this many repeats (= `--gadma_repeats`: off) |
| `--founder_tests` | true | CI refit step: adjusted LRT of every size change after a split |
| `--population_refinement` | – | Sample table from `scripts/refine_populations.py`: refined populations for GADMA, ψ/TDOA and the cline (see *Refining the populations*) |
| `--psi_downsample` | 2 | chromosomes per population for ψ |
| `--psi_bootstrap`, `--psi_block_bp` | 100, 1 Mb | Block bootstrap of the ψ origin and the cline (blocks of fixed genomic length) |
| `--grid_step`, `--grid_margin`, `--grid_margin_max` | 0.25°, 5°, 40° | Origin search grid (follows the shortest longitude arc, across 180° when needed). While the optimum is on the grid edge the margin doubles, up to `--grid_margin_max`; still on the edge, the origin is reported as a direction, with no interval |
| `--gadma_extra_params` | – | File of additional GADMA parameter lines (e.g. `Directory with bootstrap: ...`, split-time bounds) |

## Outputs

```
results/
├── variant_calling/         (--input) cohort.vcf.gz(.tbi): joint-genotyped raw VCF; gvcf/ per-sample GVCFs;
│                            fastp/ trimming reports; qc/ read_mapping_qc.tsv, mapping_summary.json (warnings),
│                            <sample>.bam_qc.json, mapping_damage.png, mapping_depth.png; bam/ (--save_alignments);
│                            callable_sites.json/.tsv (joint, per-population, per-sample callable bp)
├── genotype_qc/             genotype_qc_samples.tsv, genotype_qc_populations.tsv, genotype_qc_summary.json
├── vcf_site_filter/         site/genotype-filtered VCF, site_filter_summary.tsv (sites kept per step), bcftools stats
├── vcf_sample_qc/qc/        sample_qc.tsv, keep_samples.txt, popmap.qc.txt, clone_groups.tsv, relatedness.tsv, pca.tsv,
│                            qc_summary.json (incl. warnings), figures/ (sample_qc, pairwise_distance, pca)
├── filtered_vcf/            final analysis VCF + bcftools stats
├── sfs/                     <set>__<order>.fs (dadi/moments format) + .json (projections, sites used, site_fraction)
├── gadma/<set>/             full GADMA output directory per topology run + params file
├── gadma_summary/<set>/     .summary.json (topology, splits, sizes, migrations, recomputed logL), demes YAML, demesdraw plot
├── ancestral/ (in prepare)  ancestral_alleles.summary.tsv/json: SNPs polarised per outgroup
├── gadma_ci/                <run>.ci.tsv / .ci.json: 95% CIs for each best model;
│                            <run>.ci_refit.json/.tsv: fallback CIs for each set's best model when Godambe failed
├── old_sample_sensitivity/  sensitivity_populations/psi/samples/specimens.tsv, sensitivity_summary.json (with --sample_years)
├── structure/               fstats_*.tsv, admixture/ (cv_errors, K*.Q), treemix/ (m*.treeout.gz …)
├── temporal_signal/        temporal_signal.json (slope, bootstrap CI, randomisation p, rate per year, verdict), temporal_signal_samples.tsv
├── origin/                  psi_pairs.tsv (all pops), psi_grid/bootstrap.tsv (TDOA over origin_pops), psi_summary.json,
│                            psi_specimen_*.tsv (with --sample_coords),
│                            diversity_by_pop.tsv (He, π, θW, Tajima's D), diversity_grid.tsv, diversity_summary.json
├── report/
│   ├── demorigin_report.html     summary verdicts, interactive Leaflet map, tables, all figures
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
└── pipeline_info/
    ├── software_versions.yml     nf-core style: process -> {tool: version}, plus Nextflow and pipeline version
    ├── software_versions.tsv     one row per tool/version, which processes used it, and its citation
    ├── software_methods.md       ready-to-edit methods paragraph (only tools that actually ran) + references
    └── execution report / timeline / trace / DAG
```

**Excel workbook (`tables/demorigin_results.xlsx`).** A README sheet describes every sheet and its key columns. Sheets: Summary (report conclusions), Run_info (versions, command line, every parameter), Read_mapping, Callable_sites (with `--input`), Genotype_QC_samples, Genotype_QC_populations, QC_site_filters, QC_samples, QC_clone_groups, QC_relatedness, QC_PCA, Population_stats (He, π, θW, Tajima's D), Psi_pairs, Psi_specimen_pairs, Psi_specimen_points, Origin_estimates, Topology_ranking, Model_tests, GADMA_runs (units, effective length, runtime, resumes, reused), GADMA_repeats, Repeat_parameters, GADMA_CI_refit, Clonality_rbard, Goodness_of_fit, Trio_consistency, Trio_time_order, Split_timeline, Split_timeline_checks, Pilot_summary, Sensitivity_*, GADMA_parameter_CI, GADMA_demes, GADMA_epochs, GADMA_splits, GADMA_migration, Software_versions, References. Sheets appear only when the step ran. Numbers are stored as numbers, headers are frozen, and every sheet has filters.

**Software versions.** Every module records the versions of the tools and Python libraries it actually used, including GADMA, moments, dadi, demes, numpy, scipy and matplotlib, not just the scripts. These records are merged at the end of the run.

**Maps** are drawn with cartopy from Natural Earth coastlines, land, ocean and borders bundled in `assets/natural_earth` (public domain, 1:50m for regional maps and 1:110m for continental ones), so the report needs no internet access. If the files cannot be read, the maps are drawn without coastlines and the run log says so.

**Reading ψ:** ψ(i,j) > 0 means derived alleles are at higher frequency in *i*, i.e. *i* is farther from the origin. The populations with the most negative mean signed ψ sit nearest the origin.

## Caveats worth taking seriously

- **Clonality / selfing.** SFS methods assume random mating within populations. Clone correction keeps one representative per MLG; the r̄d test then flags populations whose remaining genotypes still show clonal or inbred structure. Treat a bottleneck inferred for a flagged population as unconfirmed.
- **Polarisation.** `--ancestral ref` with a reference genome from one ingroup isolate biases ψ toward that isolate's population. Prefer an outgroup species or reconstructed AA.
- **Sampling geometry.** If populations lie roughly on a line, TDOA can only say the origin is "beyond" one end; the report flags any optimum on the grid edge.
- **Populations across the Pacific.** The origin grid follows the shortest arc of longitude holding the populations, so a set with Fiji (178° E) and the Americas is searched across the Pacific and not the long way round (before 1.17 the grid stopped at ±180°). Bootstrap intervals in longitude are taken around their circular mean and given as [west, east]; across 180° the west bound is numerically larger. The report's maps are drawn in one continuous frame centred on the populations, and ancestral demes are placed at the circular mean of their descendants' longitudes.
- **Single expansion assumption.** Multiple introductions, admixture between expansion fronts, or human-mediated long-distance movement violate TDOA. The introductions analysis (above) tests for the first.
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
- End masking works. Without it (`--damage_mask_bp 0`), 124 false C→T/G→A SNPs private to the two historical samples entered the VCF, and precision dropped to 90.6%. With the default 3 bp mask, 6 remained.
- One sample on two lanes was merged into one sample. One historical sample was recognised from its year alone (`is_historical` blank, collected 1935).

**1.9.0 additions (same test, regenerated with PCR duplicates, multi-library and contaminated samples):**
- **Libraries:** with its two libraries named, the historical sample's duplicate rate was 24.0% (simulated PCR duplicate rate 23.1%). Labelled as one library, as before 1.9.0, it was 25.5%: real molecules from different libraries were being discarded.
- **Automatic damage mask:** it chose 7 bp for both historical samples (the simulated damage still exceeds 1% at position 7) and 0 bp for all modern ones. Damage-type false SNPs private to the historical samples fell from 6 (fixed 3 bp) to 3.
- **Mixture check:** it flagged the 25%-contaminated sample (robust z = 6.9; 36% lopsided hets vs 15% expected) and nothing else. An earlier share-based version also flagged a clean sample from the low-diversity population; the per-bp test fixed that.
- **Reference bias:** no trend was reported, which is correct here because the reference is ancestral to all populations (ρ ≤ 0.31, p ≥ 0.37).
- **Callable length:** π per callable bp for the large population was 0.0045, against the simulated θ = 4Neμ = 0.004. The 12% excess was the low-depth heterozygote bias fixed in 1.18 (depth floor 8): it is now 0.0039. GADMA ran in absolute units with the 91 kb callable length taken from the GVCFs. The tiny test fits did not converge, so their times are not a dating test.
- **Thinning:** at 2 kb it kept 3.8% of SNPs, and the factor reached the SFS. Before 1.9.0, absolute times from such a run would have been ~26× too small.
- **GVCF input:** a sample supplied as an existing GVCF, without index, gave identical calls.

**1.9.1:**
- **Merged fragments:** both-end duplicate marking brought the historical samples' duplicate rate from 24.0% / 25.9% to 22.7% / 23.0% (simulated 23.1%), raising their usable depth from 9.6–9.8× to 9.95×. On duplicate-free merged reads, MarkDuplicates had marked 3.5% and both-end marking 0.06%.
- **BAM input:** a BAM holding both libraries of a sample kept them (24.0% duplicates, as for the FASTQ route with MarkDuplicates alone).
- **Item 4:** a toy pipeline confirmed that a sample's trimming reports are grouped when its own units finish (1 s) rather than when the slowest sample's do (8 s).

**Long-run machinery (real GADMA runs on the test data):**
- A fit killed twice (once before its first new checkpoint) and then resumed reported 2 resumes and the runtime of all three attempts. Its convergence plot covered all three log segments, with the resumes marked.
- Rerunning with identical inputs reused the finished fit in 1.4 s.
- The refactored Godambe step reproduced the previous intervals exactly (same logL, CLAIC and gradients).
- On a non-converged best model, the fallback raised the log-likelihood by 104 units by re-optimising, found that Godambe still failed there, and produced bootstrap-refit intervals. It also warned that the capped refits make those intervals too narrow.

## Power study: can your data answer the question?

`power/` simulates your hypotheses with your sample design and runs the pipeline on every replicate, so you can see what it recovers before you rely on it:

```bash
python power/power_study.py simulate --scenarios power/scenarios.yml --replicates 10 --outdir power_runs \
    --profile slurm,singularity --extra '--gadma_repeats 8'
bash power_runs/run_all.sh          # or submit each line as a job
python power/power_study.py summarize --outdir power_runs
```

- **`power/scenarios.yml`** is a worked example from one study (an introduced species spreading from Asia); copy it and replace the populations, coordinates, design and hypotheses with your own. `threshold_year` is optional. It holds:
  - the sample design: modern samples per population, and the collection year of each historical specimen;
  - missingness (higher for historical specimens) and residual damage errors;
  - the rates used to simulate, and the (deliberately imperfect) rates the analysis assumes;
  - in the example, three hypotheses: Asian origin with the Americas founded after 1492, spreading north to south, and a recent Australian bottleneck; the same with an ancient (pre-human) separation of the Americas; and an American origin.

  Edit the design and parameters to match your collection and the ranges you consider plausible.
- **Historical specimens** are sampled at their collection year, so the simulation contains the temporal structure the models ignore.
- **Scored per replicate:**
  - **topology:** the first-diverging population of each fitted trio;
  - **origin:** the population nearest each origin estimate, ψ and the cline;
  - **dating:** P(after 1492) for the focal split, called correct at ≥ 0.95 / ≤ 0.05;
  - **bottleneck:** the estimated founding size of the most bottlenecked population.

  `power_summary.tsv` / `.md` give the per-scenario rates.

**What a first test replicate already showed** (Asian origin, Americas founded 400 years ago with a strong founder event; one trio, minimal GADMA settings, constant-size 1,1,1 model):
- topology and both origin estimates were right;
- the Asia–America split was dated to ~5,400 generations, far older than 1492.

A second replicate under an American origin gave the *same* topology. ψ and the cline correctly placed the origin in North America, and the ancient Asia–America split was dated on the right side of 1492.

A constant-size model cannot represent a founder bottleneck followed by growth, so it explains the bottleneck's drift as a long separation. For dating introductions, fit structures with a founding epoch (`--model_structures '1,1,1;1,2,2'`) and check them with the power study before trusting dates. The pipeline flagged that fit (no CI, not at an optimum, not reproduced), and dates from such fits are now worded conditionally.

One thing the power study makes plain: under both an Asian and an American origin, the trio (Asia, N. America, S. America) has the same rooted topology. Topology alone cannot separate the origin hypotheses; that has to come from where the founder bottlenecks are, from the diversity cline and from ψ.

## Reading the report

The summary is grouped into three blocks:
- **Answers:** origin estimates, best topologies, founder events, dated splits. An answer that carries its own warning is marked ⚠.
- **Caveats that change interpretation:** non-convergence, poor fit, inconsistent sets, mixed samples, reference bias, removed old specimens.
- **Data notes:** QC counts, units, descriptive statistics; collapsed by default.

Each verdict's group is set where the report writes it. A few content-dependent ones (goodness of fit, repeat agreement, dating, clonality, old-specimen sensitivity) are sorted by their wording. A test builds a whole report from `tests/data/report_fixture` and fails if any warning lands among the collapsed notes.

The same grouping is in `summary_verdicts.txt`, `summary_verdicts.tsv` and the Excel `Summary` sheet.

## Testing

Three layers, also run by `.github/workflows/ci.yml`:

```bash
python -m pytest tests/unit -q              # 130 unit tests, seconds (bcftools/pysam/msprime tests skip if absent)
bash tests/run_stub_matrix.sh               # 26 stub runs: main switches + inputs that must be rejected
nextflow run . -profile test_calling,conda --outdir results_tc && python tests/check_truth.py results_tc
```

- **Unit tests (`tests/unit/`)** cover:
  - the shared readers;
  - the damage-mask decision;
  - the binomial skew and permutation statistics, with a synthetic mixed sample;
  - both-end duplicate marking on a hand-built BAM;
  - callable sites on hand-built GVCFs;
  - the SFS thinning share;
  - the mapping flags;
  - the cline statistic switch;
  - report helpers.
- **The stub matrix** runs the workflow wiring over non-default settings: skip-QC/haploid/transversions, pilot, model comparison, fixed damage mask, `--exclude_mixed`, and an absolute-path samplesheet. It also checks that bad inputs are refused with the right message.
- **`tests/check_truth.py`** compares a real test run with the simulated truth:
  - SNP recall/precision;
  - per-sample concordance;
  - damage-type false SNPs;
  - per-sample duplicate rates against the simulated rate;
  - damage masks;
  - historical samples surviving QC;
  - exactly the contaminated sample flagged;
  - no reference-bias signal;
  - π per bp against θ;
  - callable fraction.

  It fails, for example, on output from before both-end duplicate marking.
- **CI:** lint, unit tests and the stub matrix run on every push. The real run with the truth check runs weekly and on demand.
- **Environments:** `tests/check_consistency.py` also checks that each module's conda environment matches the container environment for its label. Python packages are pinned to exact versions (a dry-run conda solve confirmed each environment resolves).

## Citations

- Noskova et al. 2023. GADMA2: more efficient and flexible demographic inference from genetic data. *GigaScience* 12: giad059.
- Noskova et al. 2020. GADMA: Genetic algorithm for inferring demographic history of multiple populations from allele frequency spectrum data. *GigaScience* 9: giaa005.
- Peter & Slatkin 2013. Detecting range expansions from genetic data. *Evolution* 67: 3274–3289.
- Ramachandran et al. 2005. Support from the relationship of genetic and geographic distance in human populations for a serial founder effect originating in Africa. *PNAS* 102: 15942–15947.
- Jouganous et al. 2017 (moments); Gower et al. 2022 (demes); Danecek et al. 2021 (bcftools).
- Variant calling (`--input`): Poplin et al. 2018 (GATK HaplotypeCaller / joint genotyping); Vasimuddin et al. 2019 (bwa-mem2); Chen et al. 2018 (fastp).
- Aho, Sagiv, Szymanski & Ullman 1981. Inferring a tree from lowest common ancestors with an application to the optimization of relational expressions. *SIAM J. Comput.* 10: 405–421 (BUILD, used for the cross-trio check).
- Manichaikul et al. 2010. Robust relationship inference in genome-wide association studies. *Bioinformatics* 26: 2867–2873 (KING-robust kinship).
- Agapow & Burt 2001. Indices of multilocus linkage disequilibrium. *Mol. Ecol. Notes* 1: 101–102 (r̄d).
- Baranova et al. 2015. Extraordinary genetic diversity in a wood decay mushroom. *Mol. Biol. Evol.* 32: 2775–2783, doi:10.1093/molbev/msv153 (default mutation rate).
- Hiltunen et al. 2019. Maintenance of high genome integrity over vegetative growth in the fairy-ring mushroom *Marasmius oreades*. *Curr. Biol.* 29: 2758–2765, doi:10.1016/j.cub.2019.07.025 (lower end of the default range: rate per year).
- Rambaut, Lam, Max Carvalho & Pybus 2016. Exploring the temporal structure of heterochronous sequences using TempEst (formerly Path-O-Gen). *Virus Evol.* 2: vew007, doi:10.1093/ve/vew007 (temporal signal).
- Coffman, Hsieh, Gravel & Gutenkunst 2016. Computationally efficient composite likelihood statistics for demographic inference. *Mol. Biol. Evol.* 33: 591–593 (Godambe CIs, CLAIC).
