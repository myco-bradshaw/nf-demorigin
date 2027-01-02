# demorigin: Usage

> Every parameter, with its type and default, is listed in [parameters.md](parameters.md) (generated from `nextflow_schema.json`; `nextflow run myco-bradshaw/nf-demorigin --help --help_full` prints the same). This page explains the ones that need it.

How to prepare the inputs, run the pipeline and choose its options. What each output means is in [output.md](output.md); how each analysis works, in [methods.md](methods.md). Sections refer to each other by name in *italics*; they may be in any of the three documents.

## Contents

- [Adapting to your data](#adapting-to-your-data)
- [Quick start](#quick-start)
- [Inputs](#inputs)
- [Key parameters](#key-parameters) and [which mutation rate to use](#which-mutation-rate)
- [Starting from reads: GATK4 variant calling (`--input`)](#starting-from-reads-gatk4-variant-calling---input)
- [VCF QC (runs by default)](#vcf-qc-runs-by-default)
- [Polarising with an outgroup genome (no recalling)](#polarising-with-an-outgroup-genome-no-recalling)
- [Designs with long-distance (e.g. human-mediated) dispersal](#designs-with-long-distance-eg-human-mediated-dispersal)
- [Running with containers](#running-with-containers)
- [Pilot run (do this before the full runs)](#pilot-run-do-this-before-the-full-runs)
- [Choosing the demographic method](#choosing-the-demographic-method)
- [Choosing the tree (`--topologies`)](#choosing-the-tree---topologies)
- [Speeding up GADMA and checking a running fit](#speeding-up-gadma-and-checking-a-running-fit)
- [Long runs: checkpoints, retries and the cluster](#long-runs-checkpoints-retries-and-the-cluster)
- [Refining the populations (`--refine_populations`)](#refining-the-populations---refine_populations)
- [Power study: can your data answer the question?](#power-study-can-your-data-answer-the-question)
- [Testing](#testing)

## Adapting to your data

Nothing in the pipeline is tied to one organism or study: haploid, diploid or mixed samples of any species, in populations you define. Polyploid genotypes are not supported. What you supply:

| You supply | How | Notes |
|---|---|---|
| Genotypes | `--vcf` (any caller) or `--input` reads/BAMs + `--reference` | haploid, diploid, or haploid samples among diploid ones (`--sample_ploidy`) |
| Which sample is in which population | `--popmap` (VCF route) or the samplesheet's `population` column | names of letters, digits and `_`, starting with a letter |
| **Which populations to analyse** | `--populations 'A,B,C'`, a file of names, or a populations table | default: all; the outgroup is always kept |
| Samples to leave out | `--exclude_samples 'S1,S2'` or a file | e.g. a failed library, without editing the popmap |
| Where each population is (optional) | `--pop_coords` or the populations table | population centroids, decimal degrees. Only the search for the geographic origin needs them: without any, add `--skip_origin` |
| An outgroup (optional) | `--outgroup_pop`, or `--outgroup_genomes` | polarises alleles; without one the spectra are folded |
| Where the origin may be | `--origin_pops` or the table's `origin` column | e.g. the native range; default all |
| Dating (optional) | `--mutation_rate`, `--generation_time`, ranges | your organism's: [there is no default](#which-mutation-rate). `--dating_threshold_year` compares each split with a year that matters to your question |
| Order of spread (optional) | `--demography diyabc` with `--diyabc_source`, `--diyabc_regions` | see [Choosing the demographic method](#choosing-the-demographic-method) |
| Your cluster (optional) | `-profile slurm`, or `-profile slurm_tiered` with `--slurm_queues`, `--slurm_hours` | one partition, or three by job length |

**What to check for your species:**

- **Sex chromosomes and organelles.** The models assume that every site has the same ploidy in every sample. Leave X, Y, Z, W, mitochondrial and plastid sequences out of the VCF, for example with `bcftools view -t ^chrX,chrY,chrM`.
- **How far linkage reaches.** Some steps need SNPs that are nearly independent. The defaults suit genomes in which linkage fades within a few kb. The haplotype checks report the distance at which it halves in your data; where that is tens of kb, raise `--thin_window` (10 kb), `--diyabc_min_distance` (4 kb) and `--clonality_block_bp` (100 kb) to several times that distance.
- **Genome size.** Block bootstraps need at least 50 blocks: lower `--psi_block_bp` (1 Mb) for genomes under about 50 Mb, and `--bootstrap_block_bp` (500 kb) under about 25 Mb. On the reads route each sample is called in one job, which takes hours at 50 Mb and days for a genome the size of a mammal's: for large genomes, bring a VCF or GVCFs. Reference sequences over 536 Mb have to be split for GATK.
- **Reproduction.** Selfing and clonal growth break the models' assumption of random mating. The clonality step flags it.

The quickest start is `python3 scripts/demorigin_setup.py`, which lists the populations it finds in your data and asks which to use; or copy **`assets/params_template.yml`**, fill it in, and run with `-params-file`.

**Choosing populations at run time.** The same data can be analysed for different questions without editing any input file:

```bash
nextflow run myco-bradshaw/nf-demorigin -profile singularity -params-file my_params.yml --populations 'PopA,PopB,PopC'
nextflow run myco-bradshaw/nf-demorigin -profile singularity -params-file my_params.yml --populations focal_pops.txt --outdir results_focal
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
- Run with `--populations populations.csv` and leave `--pop_coords` out.

## Quick start

### Guided setup (recommended for a first run)

```bash
python3 scripts/demorigin_setup.py            # checks the software, asks about your data, writes ./demorigin_run/params.yaml
# then run the command it prints, e.g. on a SLURM cluster:
sbatch -p long -t 30-00:00:00 -c 2 --mem 8G -J demorigin --wrap \
    'nextflow run myco-bradshaw/nf-demorigin -profile singularity,slurm -params-file demorigin_run/params.yaml -resume'
```

The setup script needs only Python 3.8+. It:
1. **Checks the machine:** Java 17+, Nextflow, conda/mamba, Docker, Singularity/Apptainer, SLURM, CPUs, memory and free disk, with an install hint for anything missing (`--check` does only this).
2. **Asks about the run:** VCF or reads; the metadata table (it builds the samplesheet or popmap and the coordinates from it, see below); outgroup; ploidy; which populations to analyse and any samples to leave out; the demographic method and its population sets; mutation rate, generation time and callable length; software profile; local or SLURM (one partition, or three tiered partitions you name); output and work folders. Defaults are shown in brackets.
3. **Checks the inputs against each other:** every ingroup population has coordinates (when you gave any); the outgroup and `--pop_sets` names exist; the samplesheet passes the pipeline's own rules; popmap names are in the VCF.
4. **Writes a run folder:** `params.yaml` (every choice; edit it and run again), `answers.json` (replays the setup without questions: `--answers answers.json -y`), the samplesheet or popmap and coordinates it made, and, when running on this machine rather than SLURM, `local.config` with the per-task CPU, memory and time ceilings.
5. **Prints the commands:** a short test run on the bundled data, and the run itself: `nextflow run … -profile <software>[,clark | slurm_tiered | slurm] -params-file params.yaml -resume`, on SLURM wrapped in an `sbatch` head job. Run the same command again to resume. The images (or conda environments) go to one cache folder shared by every run (`~/.cache/demorigin/<profile>`, through `NXF_SINGULARITY_CACHEDIR` and the like), so they download once.

There is nothing to build: the software comes as prebuilt images (see *Running with containers*). Run folders made by setup scripts before 1.26 (`run_demorigin.sh`, `demorigin.config`, `build_containers.sh`) still work with the version they were made for; for this one, rerun the setup with `--answers answers.json`.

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
nextflow run myco-bradshaw/nf-demorigin -profile conda \
    --vcf raw_calls.vcf.gz \
    --popmap popmap.txt \
    --pop_coords coords.csv \
    --outgroup_pop OUTGROUP \
    --pop_sets 'PopA,PopB,PopC;PopA,PopD,PopE' \
    --outdir results
```

Profiles: `singularity`/`apptainer` or `docker` (prebuilt images, pulled on first use), `conda`/`mamba` (environments from the module recipes), or `wave` (images built on the fly). Add `slurm` or `slurm_tiered` to run on a SLURM cluster (or `clark`, at Clark University).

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

**`--input`** + **`--reference`** — instead of `--vcf`: a samplesheet (`.csv` or `.tsv`; `scripts/make_samplesheet.py` writes one) of FASTQ/BAM files to map and genotype first (see [Starting from reads](#starting-from-reads-gatk4-variant-calling---input)). `--popmap` is then optional.

**`--popmap`** — one line per sample, `sample population`, separated by spaces or tabs (GADMA format):
```
sample_01  PopA
sample_02  PopA
og_01      OUTGROUP
```
- Population names hold letters, digits and `_`, and start with a letter: `PopA`, `North_Sea`, `pop1`. The files that store GADMA's models take no others. Any other name (`1`, `North-Sea`, `St.Kilda`) stops the run at the start, with a suggestion.
- A sample listed with two populations, or an `--outgroup_pop` that no sample has, also stops it.

**`--pop_coords`** — CSV with a header (or put the coordinates in a `--populations` table instead):
```
population,latitude,longitude
PopA,42.36,-71.06
```
Only the search for the geographic origin (ψ/TDOA and the diversity cline) and the maps use coordinates. Without any, run with `--skip_origin`. A population missing from the file is left out of that search, with a warning.

## Key parameters

The options most runs set, by topic. Every option, with its type and default, is in [parameters.md](parameters.md).

**Data and populations**

| Parameter | Default | What it does |
|---|---|---|
| `--vcf` with `--popmap`, or `--input` with `--reference` | – | The data: see [Inputs](#inputs) |
| `--populations`, `--exclude_samples` | all, – | Which populations to analyse (a list, a file or a table) and which samples to leave out: see [Adapting to your data](#adapting-to-your-data) |
| `--pop_coords` | – | Population coordinates, for the search for the geographic origin. Without any, add `--skip_origin` |
| `--sample_years`, `--old_sample_year` | –, 1950 | Collection years: old-specimen checks and the temporal signal. Specimens collected before `--old_sample_year` count as old |
| `--ploidy`, `--sample_ploidy` | `auto`, – | `haploid` for haploid organisms (even if called as diploid); a `sample,ploidy` table for haploid samples among diploid ones. Polyploid genotypes stop the run |

**Quality control**

| Parameter | Default | What it does |
|---|---|---|
| `--skip_qc` | false | The VCF is already filtered: go straight to the final filter |
| `--min_gt_depth`, `--min_gq` | 8, 20 | Genotypes below these become missing |
| `--max_sample_missing`, `--max_sample_missing_old` | 0.5, – | Samples missing more are removed; a looser limit for old specimens |
| `--min_pop_call_rate` | 0.5 | Share of its samples each population needs genotyped at a site |
| `--clone_threshold` | 0.005 | Largest distance at which two samples count as one clone. Check it against `figures/pairwise_distance.png` |
| `--relatedness_threshold`, `--remove_relatives` | 0.35, false | Flag related samples; keep one of each group |
| `--exclude_mixed` | false | Leave out samples flagged as mixed or contaminated, before relatives are looked for (default: report them) |
| `--transversions_only` | false | Drop the SNP types that DNA damage creates |
| `--damage_mask_bp` | unset | Reads route: bases masked at read ends. Unset: each sample's own measured damage tail |

**Ancestral alleles and origin**

| Parameter | Default | What it does |
|---|---|---|
| `--outgroup_pop` or `--outgroup_genomes` | – | An outgroup in the VCF, or genomes, reads or BAMs of one. Without either, spectra are folded and ψ is skipped |
| `--ancestral` | set from the outgroup | `outgroup`, `aa` (INFO/AA), `ref` or `none` |
| `--origin_pops` | all | Populations searched for the origin (ψ/TDOA, diversity cline) |
| `--sample_coords` | – | Each specimen's own coordinates, for a finer ψ/TDOA within `--origin_pops` |

**Demographic models**

| Parameter | Default | What it does |
|---|---|---|
| `--demography` | `gadma` | `gadma`, `diyabc`, `gadma,diyabc` or `none`: see [Choosing the demographic method](#choosing-the-demographic-method) |
| `--pop_sets` | all, if 3 or fewer | GADMA fits at most three populations at a time: `'A,B,C;A,D,E'`, or `auto` for trios that cover every pair (4 trios for 5 populations). Needed with more than 3 populations |
| `--topologies` | `all` | Trees fitted per trio: see [Choosing the tree](#choosing-the-tree---topologies) |
| `--final_structure`, `--model_structures`, `--test_migration` | `2,1,1`, –, false | Time periods of the model; several to compare; each also without migration |
| `--gadma_repeats`, `--min_repeats_agree` | 10, 3 | Independent repeats per fit, and how many must reach the same best likelihood before a fit is interpreted |
| `--n_bootstrap` | 100 | Block-bootstrap spectra, for model ranking and confidence intervals |
| `--diyabc_source`, `--diyabc_regions` | – | DIYABC: the population nearest to the source, and the two or three regions whose spread is asked about |
| `--diyabc_test_origin` | false | DIYABC: also test where the populations come from |
| `--refine_populations` | `off` | Split regions that hold several lineages: see [Refining the populations](#refining-the-populations---refine_populations) |
| `--pilot` | false | One fit at real settings, to see run time and convergence first |

**Dates**

| Parameter | Default | What it does |
|---|---|---|
| `--mutation_rate`, `--mutation_rate_range` | – | Per site per generation, for your organism: see [Which mutation rate?](#which-mutation-rate) |
| `--generation_time`, `--generation_time_range` | – | Years per generation |
| `--callable_length` | reads route: counted | Callable base pairs of the genome, invariant sites included. Needed for generations on the VCF route |
| `--dating_threshold_year`, `--sampling_year` | –, median collection year | A year to compare the split dates with; the year dates count back from |
| `--recombination_rate` | – | cM per Mb: gives the crashes found by the haplotype checks an age in generations |

**Running**

| Parameter | Default | What it does |
|---|---|---|
| `--outdir` | `results` | Results folder |
| `-profile slurm` with `--slurm_queue`, `--slurm_options` | – | One SLURM job per task, in one partition |
| `-profile slurm_tiered` with `--slurm_queues`, `--slurm_hours` | – | Three partitions by job length: see [Long runs](#long-runs-checkpoints-retries-and-the-cluster) |
| `--skip_structure`, `--skip_origin`, `--skip_haplotype_checks`, `--skip_museum_bias` | false | Leave out a line of analysis |

Numbers on the command line: write small rates in full (`0.00000001`), because `1e-8` is read as text there. In a params file `1.0e-8` works.

### Which mutation rate?

The pipeline has no built-in rate. Without `--mutation_rate`, GADMA's split times are relative: comparable between population sets, but not generations or years. Everything else (tree, relative sizes, origin, structure, haplotype checks) works without one.

Direct estimates, from parents and offspring or from lines kept for many generations, differ about a hundredfold between organisms:

| Organism | Rate per site per generation | Source |
|---|---|---|
| 68 species of mammals, birds, reptiles and fishes | varies 40-fold; a value for each species | [Bergeron et al. 2023](https://doi.org/10.1038/s41586-023-05752-y) |
| *Arabidopsis thaliana* | 7.0 × 10⁻⁹ | [Weng et al. 2019](https://doi.org/10.1534/genetics.118.301721) |
| *Drosophila melanogaster* | 2.8 × 10⁻⁹ (1.0–6.1) | [Keightley et al. 2014](https://doi.org/10.1534/genetics.113.158758) |
| *Heliconius melpomene* (butterfly) | 2.9 × 10⁻⁹ (1.3–5.5) | [Keightley et al. 2015](https://doi.org/10.1093/molbev/msu302) |
| *Schizophyllum commune* (mushroom) | 2.0 × 10⁻⁸ (1.1–4.1) | [Baranova et al. 2015](https://doi.org/10.1093/molbev/msv153) |
| *Rhodotorula toruloides* (yeast), per cell division | 1.9 × 10⁻¹⁰ | [Long et al. 2016](https://doi.org/10.1093/gbe/evw286) |

- **Take the closest relative with a similar life cycle,** and say in your methods that the rate is borrowed. Rates per cell division (microbes) are not rates per generation of a multicellular organism.
- **Give a range,** not only a value: `--mutation_rate_range` widens the dates to match, and the rate's uncertainty is usually larger than the fit's.
- **A rate per year** (from fossils or dated samples) becomes one per generation when multiplied by the generation time.
- **Specimens collected over many decades** may carry a clock of their own, which then dates the splits, whatever plausible `--mutation_rate` was given ([temporal signal](methods.md#which-rate-dates-the-splits)).

## Starting from reads: GATK4 variant calling (`--input`)

Give a samplesheet and the reference instead of `--vcf`/`--popmap`:

```bash
nextflow run myco-bradshaw/nf-demorigin -profile conda --input samples.csv --reference genome.fa --pop_coords coords.csv ...
```

```
sample,population,fastq_1,fastq_2,bam,is_historical,year,library,gvcf,ploidy
S001,PopA,reads/S001_R1.fq.gz,reads/S001_R2.fq.gz,,,2019,,,
S002,PopA,reads/S002_L1_R1.fq.gz,reads/S002_L1_R2.fq.gz,,,2021,,,
S002,PopA,reads/S002_L2_R1.fq.gz,reads/S002_L2_R2.fq.gz,,,2021,,,
MUS1904,PopB,reads/MUS1904_A_R1.fq.gz,reads/MUS1904_A_R2.fq.gz,,,1904,MUS1904_libA,,
MUS1904,PopB,reads/MUS1904_B_R1.fq.gz,reads/MUS1904_B_R2.fq.gz,,,1904,MUS1904_libB,,
OLD07,PopC,,,bams/OLD07.bam,true,,,,
HAP03,PopC,reads/HAP03_R1.fq.gz,reads/HAP03_R2.fq.gz,,false,2021,,,haploid
S050,PopA,,,,,2018,,gvcf/S050.g.vcf.gz,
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

   With `--damage_mask_bp` unset (the default, auto), *n* is each sample's own **damage tail** from its BAM_QC profile: the furthest position from either molecule end where C→T (5′) or G→A (3′) still exceeds the interior rate by `--damage_mask_threshold` (0.01), capped at `--damage_mask_max` (10).
   - Every sample is judged by its data. A well-preserved specimen loses nothing; a heavily damaged one loses 7–10 bp; an old specimen mislabelled as modern is masked anyway.
   - Too few reads to measure a profile: 3 bp for historical samples, 0 for the others.
   - A number masks that many bases, in historical samples only.
   - The masks used are listed in the report. The VCF-level damage proxy and `--transversions_only` remain available on top.
7. `HAPLOTYPECALLER` per sample in GVCF mode (the sample's `ploidy`, else `--ploidy haploid` → ploidy 1, otherwise 2; tissue with two genomes per cell, such as a dikaryotic fungus, is called as diploid), with base/mapping quality ≥ 20.
8. `JOINT_GENOTYPING`: GenomicsDBImport over all contigs (small contigs packed into shared partitions, so fragmented assemblies work) and GenotypeGVCFs, in one job.

The cohort VCF then goes through the normal **VCF QC**. Its GATK hard filters (QD < 2, FS > 60, MQ < 40, SOR > 3, MQRankSum < −12.5, ReadPosRankSum < −8; `--gatk_hard_filters`), QUAL, depth and genotype masking apply exactly as they would to a VCF you called yourself. The report gets a "Read mapping and variant calling" section (per-sample table, damage-profile and depth plots), and the workbook a `Read_mapping` sheet.

**Memory.** GATK steps leave part of the task memory outside the Java heap: 20% for HaplotypeCaller, 30% for GenomicsDB, which works largely in native memory. A Java out-of-memory error (`bin/gatk_oom.sh`) or a kill is retried twice, with the memory growing each attempt.

**Callable sites (`CALLABLE_SITES`).** After sample QC, the per-sample GVCFs of the retained samples give, for every position, whether each sample is callable under the *same* rules the VCF QC applies to the SNPs:
- genotype depth ≥ `--min_gt_depth` and GQ ≥ `--min_gq` (reference blocks included);
- each population at `--min_pop_call_rate`;
- summed depth (over all samples, like INFO/DP) at most the **same cap** the site filter applied to the SNPs (from its summary);
- not within `--snp_gap` bp of an indel and not at another variant type (multiallelic sites, MNPs), where the site filter cannot keep a SNP; read from the raw joint VCF, with the same window bcftools `--SnpGap` uses;
- `--max_missing` if set, counted over all samples including the outgroup, as bcftools does for the SNPs.

The per-population counts pass the same depth, indel and missingness masks, and π per callable bp counts a SNP for a population only where that population passes its call rate (the rule its callable bp uses).

**Site-quality filters.** QUAL and the GATK hard filters remove SNPs but have no invariant-site counterpart, so if the removed SNPs were real, θ, sizes and split times in absolute units come out too small by the share removed (dates too recent: biased toward a recent, human-mediated split). The share is in `callable_sites.json` (`site_quality_snp_survival`) and the report. `--scale_length_by_site_filters` scales the callable length by it; it is off by default because these filters also remove false SNPs, so the truth lies between the two.

With `--skip_qc` the SNPs get no genotype masking or depth cap, so the callable sites are counted without them too (any called position), with a warning.

This gives the genome-wide **callable length** for absolute units. With `--input --mutation_rate …` and no `--callable_length`, GADMA uses it automatically, so the length matches the SNPs instead of being a guess. It also gives per-population and per-sample callable bp for diversity per callable base pair (`callable_sites.tsv`, Excel `Callable_sites`).

**Cost.** On a ~50 Mb genome, mapping and HaplotypeCaller take roughly 0.5–3 h per sample at 10–30× and run side by side; joint genotyping is one job that grows with the sample count. Per-sample GVCFs are published (`--save_gvcf`), so adding samples later only needs the new ones called plus a new joint-genotyping step. Duplicate-marked BAMs are published only with `--save_alignments`.

**Transversions-only, thinning and absolute units (all routes).** `--transversions_only` (and thinning, when `--thin_all` puts the thinned set into the SFS) remove SNPs but not invariant sites, so the spectrum then represents only that share of the callable genome. `BCFTOOLS_FILTER` records the share of SNPs kept (`snp_subsample` in its filter log and the VCF header). In absolute units GADMA's sequence length is scaled by it; relative units are unaffected.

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
- **Effect per sample:** with a floor of 4, heterozygosity was 11–30% too high, most in a historical sample. With 8 it was within 0–7%, for about 10 points more missing genotypes. π per callable bp went from 12% above the simulated value to 1.5% below.
- **Why it matters here:** the inflation grows as coverage falls, so it differs between museum and fresh specimens and between populations. It biases the diversity cline, ψ and the singleton end of the SFS, the signals used for origin and bottlenecks.
- The run warns when `--min_gt_depth` is below `--min_gq`/3 + 1. Haploid calls are not affected, but share the floor.
- The callable sites use the same rule, so absolute units stay consistent.

**2. Sample QC** (`VCF_SAMPLE_QC`):
- **Popmap check.** VCF samples missing from the popmap are dropped and reported; popmap samples missing from the VCF are listed.
- **Missingness.** Samples above `--max_sample_missing 0.5` are removed. Old specimens (collected before `--old_sample_year`, from `--sample_years` or the samplesheet) can get a looser cap with `--max_sample_missing_old` (say 0.9), so the few that carry the temporal signal are not lost to missingness alone. Samples kept that way are listed in the QC warnings, and the old-specimen sensitivity analysis shows whether results depend on them. A sample with almost no calls (missing near 1) adds nothing at any cap.
- **Mixed samples.** With `--exclude_mixed`, samples whose read counts show DNA of more than one individual are removed here, before clones and relatives are looked for ([how they are found](methods.md#genotype-qc-mixed-samples-reference-bias-diversity-per-bp)). Without it they stay, with a warning.
- **Clone correction.** Pairwise distances are computed on 20,000 random SNPs. Samples within `--clone_threshold 0.005` are grouped into multilocus genotypes, and the one with the least missing data is kept.
  - Distances use **transversions only** when there are ≥ 2,000 of them, so C→T damage in a museum specimen does not separate it from its modern clone.
  - When a low-coverage pair shares fewer than 500 sites in the subsample, it is re-scored on all sites. Pairs still under 500 shared sites are listed as unresolved (`clone_pairs_unresolved`), not silently passed.
  - In tests, a 98%-missing, damaged copy of a modern sample was detected.
  - Check `figures/pairwise_distance.png` and move the threshold to the gap in the histogram.
- **Relatedness** (`--relatedness_threshold 0.35`; `relatedness.tsv`, sheet `QC_relatedness`). Clone correction catches identical genotypes. Siblings, or parent and offspring, are distinct genotypes, so they pass it, yet share half their genome. Kept together, they inflate drift in their population's SFS as a smaller population would, which can mimic a bottleneck.
  - **How it is measured:** for every pair within a population (after clone correction, on transversions when there are enough):
    - **two diploids:** 2 × the KING-robust within-family kinship (Manichaikul et al. 2010). It needs no allele frequencies and is unaffected by population structure;
    - **a pair with a haploid sample** (KING needs heterozygotes): allele sharing against its expectation for unrelated samples. The expectation is computed on the pair's shared sites, conditional on each sample's genotype class there, from leave-pair-out population frequencies. Lost heterozygous calls (low-coverage or museum specimens) then do not make a sample look related to everyone.
  - **Scale:** 0 unrelated, about 0.5 full sibs or parent and offspring, 1 clones, whatever the ploidy. Pairs at or above the threshold are grouped and reported in the Data QC and the report's caveats, linked to any founder event inferred for that population.
  - **Simulated families** (unlinked sites, 20,000 SNPs): full sibs gave 0.50 (KING), haploid siblings 0.47–0.48, unrelated pairs ≤ 0.05. Two unrelated diploids with three haploid siblings flagged exactly the three. The bundled test data (no relatives) flagged nothing.
  - **Limits:**
    - Populations with fewer than 4 samples are not assessed.
    - A sample flagged as mixed is not counted as related to anyone: false heterozygotes make unrelated samples look related.
    - The allele-sharing estimate assumes most pairs are unrelated.
    - In a strongly bottlenecked population, background relatedness rises (up to 0.28 in the test data's smallest population).
    - Simulated "haploids" made by masking a diploid's heterozygous calls are not corrected for: such calls are not haploid draws.
  - `--remove_relatives` keeps one sample of each group (the one with the least missing data). The default only reports.
- **Mislabel check.** Flags samples genetically closer to another population. These are flagged, not removed; fix the popmap and rerun.
- **PCA** of retained samples.
- **Ploidy check.** Warns when genomes look haploid but were called as diploid.

**3. Final filtering** (`BCFTOOLS_FILTER`). Subset to retained samples, drop sites no longer polymorphic, apply the per-population call rate (`--min_pop_call_rate`), and, only if you set it, a global site-missingness cap (`--max_missing`; off by default, since one cap over all samples would cost every population sites wherever old specimens are missing).

Two VCFs come out:
- **every SNP** for the SFS, GADMA, ψ, the diversity cline, Tajima's D and the old-specimen check. These analyses resample genomic blocks (and fits are ranked by CLAIC), which accounts for linkage, so thinning would only discard data: one SNP per 10 kb leaves at most 5,000 SNPs on a 50 Mb genome;
- an **LD-thinned** set (`--thin_window 10kb`) for ADMIXTURE, PCA, TreeMix and the clonality test, which assume unlinked SNPs.

`--thin_all` uses the thinned set everywhere.

**4. Clonality / mating system** (`CLONALITY`). Clone correction removes repeated genotypes, but a population that reproduces partly clonally, selfs, or pools isolated groups still violates the random mating that every SFS model assumes. It also distorts the SFS in the same direction as a bottleneck. For each population the pipeline computes the standardised index of association r̄d (Agapow & Burt 2001) on the analysis VCF:
- over all loci, and over pairs of **unlinked** loci only: different contigs, or more than `--clonality_block_bp` (100 kb) apart. Physical linkage raises r̄d in any population; the unlinked version is barely affected by it and is the one that is flagged;
- p-values from permuting each locus among individuals (`--clonality_permutations 199`), and 95% CIs from a block jackknife over linkage blocks;
- **flag:** unlinked r̄d > 0.05 and p ≤ 0.01. With thousands of loci even slight LD is "significant" (≈ 0.003 in the test data), so the size of r̄d, not its p-value, is what matters;
- a flagged population that GADMA also infers to be founded by a bottleneck gets a specific warning: the bottleneck is not established until it holds without the clonal structure.

Tested on simulated data: random mating gave r̄d ≈ 0 (p = 0.6), four clonal lineages gave 0.24 (flagged), and within-contig linkage raised r̄d over all loci but not the unlinked version. Output: `clonality/clonality_rbard.tsv`, the `Clonality_rbard` sheet, and a figure in the report.

The cleaned popmap (`popmap.qc.txt`) is used by every downstream step. A site-by-site filter log and all sample QC appear in a **Data QC** section at the top of the report.

> **Haploid organisms:** if your samples are haploid but were genotyped as diploid (common with GATK defaults), use `--ploidy haploid`. Otherwise every sample is counted as two identical chromosomes, which doubles your apparent sample size and distorts the SFS. The QC warns you if your data look like this.

### Haploid samples among diploid ones (`ploidy` column, `--sample_ploidy`)

Some data sets mix ploidies: haploid cultures beside diploid specimens, male bees beside workers, gametophytes beside sporophytes. Called and counted as diploid, each haploid sample would look fully inbred: two identical chromosomes, extra homozygosity in its population, and a distorted spectrum. Mark them, and leave `--ploidy` at `auto` (or `diploid`) for the rest:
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

The *polarization check* (see *Goodness of fit*) reports the fitted share and any misassignment left on top of it. The Data QC section and the `Ancestral_alleles` sheet report how many SNPs were polarised per outgroup. A high third-allele rate means the outgroup is too divergent to align well.

## Designs with long-distance (e.g. human-mediated) dispersal

The TDOA location search assumes gradual spread over land. When some populations were reached by jumps (ships, trade, cultivation, a storm), separate the questions:

- **Direction between regions:** the pairwise **ψ matrix** is always computed for *all* populations. It does not use geography, so a jump does not invalidate it.
- **Where spread started within a region:** `--origin_pops 'A,B,C,D'` restricts the TDOA search and the diversity cline to populations where gradual spread is plausible.
- **Finer resolution:** `--sample_coords sample_coords.csv` (columns `sample,latitude,longitude`) adds a per-specimen ψ/TDOA within `--origin_pops`, using each specimen's own location instead of population centroids. It needs ≥ `--psi_downsample` chromosomes per specimen, so haploid specimens are skipped.
- **Bottlenecks:** each population's π, θW and **Tajima's D** (projected SFS; validated against tskit) are reported. A recent bottleneck shifts D upward relative to other populations.
- **Museum specimens:** `--transversions_only` drops C↔T and A↔G SNPs, which carry postmortem deamination damage. Run with and without it; conclusions that survive both are robust to damage.

## Running with containers

Every step runs in a prebuilt, pinned image: `-profile singularity` (or `apptainer`, or `docker`) pulls each one the first time it is needed. There is nothing to build.

- **The pipeline's own steps** use five images, one per conda environment in `containers/`: python (analysis and report), gadma (GADMA, moments, dadi, msprime; numpy < 2), diyabc (abcranger and compilers, only with `--demography diyabc`), tools (PLINK, ADMIXTURE, TreeMix, minimap2) and calling (GATK4, bwa-mem2, samtools; `--input` only). They are Seqera community containers, built from those files by Seqera's Wave service. `assets/containers.json` lists them, and `conf/containers_<engine>.config` hands them to the steps.
- **Steps from nf-core/modules** (fastp, samtools stats, bcftools stats, ADMIXTURE, MultiQC) and the bcftools filters use their own BioContainers or Seqera images.
- **Singularity / Apptainer** pull the images as `oras://` addresses. Point `NXF_SINGULARITY_CACHEDIR` (or `NXF_APPTAINER_CACHEDIR`) at one folder so every run shares the downloads; the setup script does. Compute nodes without internet: run once on a node that has it, or pull into the cache folder first.
- **Your own image** for an environment: `--python_container`, `--gadma_container`, `--tools_container`, `--calling_container` or `--diyabc_container` (a `.sif` path or another registry). To build them yourself without Docker, `bash containers/build_singularity.sh <folder> [python gadma diyabc tools calling]` works too.
- **`-profile conda`** uses the per-module environments. The GADMA environment compiles dadi from source (PyPI has no Linux wheel); it brings its own compiler.
- **When an environment changes**, the *containers* workflow (GitHub Actions) runs on the push, asks Wave for the new images and commits their addresses to the branch. Environments with pip packages (python, gadma) need a Seqera Platform access token, as the repository secret `TOWER_ACCESS_TOKEN`; the others build without one. CI reports environments whose image is out of date.
- **CPU counts inside containers.** GADMA, its CIs, the CI refits and `MUSEUM_BIAS` read their CPU count from `DEMORIGIN_CPUS`, which is set outside the container. `nextflow.config` passes it into Docker, Singularity and Apptainer (`envWhitelist`). Check a refit log for `bootstrap refits: 20 spectra on N CPUs`.
- Under docker or singularity the pipeline stops if an environment has neither a prebuilt image nor your own, rather than silently running host software.

## Pilot run (do this before the full runs)

```bash
nextflow run myco-bradshaw/nf-demorigin -profile singularity -params-file my_params.yml --pilot --outdir pilot
```

`--pilot` fits only the first population set, in the order given (the first label is the ancestral lineage). It fits that one topology with the most demanding model the full run would use (the most time periods in `--final_structure` / `--model_structures`, with migration unless `--no_migrations`), at your real settings: `--gadma_repeats`, the GADMA stopping rules and `--n_bootstrap`. Origin, structure and sensitivity steps are skipped. The report opens with a **Pilot run** section giving:
- wall-clock GADMA runtime and the CPUs used. Give GADMA at least as many CPUs as repeats, otherwise the repeats run in batches;
- how many repeats reached the best log-likelihood, within max(1, 0.1% of |logL|), the same criterion as the "repeats at best" column of the ranking table. If fewer than `--min_repeats_agree` (3) did, increase `--gadma_repeats`;
- whether the Godambe check finds a true optimum, whether parameters hit bounds, and whether there are enough bootstrap spectra;
- the projected CPU-hours and wall time for the full run, from the number of fits it would make (sets × topologies × models);
- a **convergence plot**: each repeat's best log-likelihood so far against time. Repeats that level off at the same value have converged. A repeat that levels off lower is stuck in a worse optimum. A repeat still climbing at the end was stopped too early;
- a **stopping-rule suggestion**: the longest pause (in GA generations) after which any repeat still found a ≥ 1 logL improvement. Setting `--gadma_stuck_generations` to about 1.25× that pause stops stalled stages sooner without cutting off an improvement. If repeats still improved after pauses close to the rule the pilot ran with (default 200), or were still improving at the end, the report says to keep it or raise it.

Look at `tables/demorigin_results.xlsx → Pilot_summary`.

## Choosing the demographic method

`--demography` says which method(s) model the history. The haplotype checks, ψ/TDOA, the diversity cline and the structure analyses run whatever you choose.

| `--demography` | Question it answers | Time | What it can't do |
|---|---|---|---|
| `gadma` (default) | Tree, population sizes, split times and migration, fitted to the frequency spectrum | Days for three populations | Order recent, small foundings: several trees often fit almost equally well |
| `diyabc` | In which order did these regions branch off, after one arrival or several? With `--diyabc_test_origin`, also: where did they come from? | An hour or two on 8 CPUs for each question | Dates, and migration that goes on for long |
| `gadma,diyabc` | Both, side by side in one report | The sum | |
| `none` | Only the analyses that need no model | Minutes to hours | |

### DIYABC Random Forest

Name the population nearest to where the others came from, and the two or three regions whose spread you want to know about:

```bash
nextflow run myco-bradshaw/nf-demorigin ... --demography diyabc \
    --diyabc_source Mainland --diyabc_regions 'North,South,Islands' \
    --diyabc_second_arrival Islands --diyabc_test_origin true
```

The last line is optional: the islands may have been colonised twice, and the origin is tested too.

The pipeline writes the possible histories, simulates thousands of data sets under each, and lets a random forest decide which ones your data resemble.

| Question | Claims compared |
|---|---|
| **Order of branching** (always) | Each region *branched off first*; *all at about the same time*; *more than one arrival*. With two regions, which have no order of branching: *one arrival* or *more than one* |
| **Origin** (`--diyabc_test_origin`) | *Near the source*, *near the regions*, or *elsewhere* |

**Unsampled populations are expected.** Most places a species passed through are usually missing from the data, so no claim says that one of your populations came straight from another. "South branched off first" holds if the South founded the others, if one of them founded the South and then the third, or if all came from places nobody sampled; each of these is simulated.

Everything is repeated without old specimens, without the SNP types that DNA damage creates and without specimens flagged as mixed, wherever that applies (`--diyabc_sensitivity false` runs the full data only).

**How to read it.** The report starts from a claim ("South branched off first") and calls it

- **well supported:** it wins every run, every run's simulations can reproduce your data, and it has at least 80% of the votes and a probability of 0.95 in the main run (70% and 0.80 in the others);
- **favoured:** it wins every run that fits, with at least 70% of the votes and a probability of 0.80 in the main run;
- **not settled:** anything less.

Separately, a claim is **ruled out** when fewer than 1% of the data sets simulated that way got as few votes as your data gives it. That is often the firmer result: the order may stay open while one candidate is excluded.

- **"Branched off first" is not "reached first".** It says whose line separated from the others' first. Where that happened, and who founded whom, needs samples from the places in between. The votes for the single histories are in `diyabc_histories.tsv`; several of them usually fit about equally well.
- **"Origin near the source" means the source or a place nobody sampled whose population is much like it.** The test sees which side lost least diversity. It cannot tell your source population from an unsampled relative, and it is the weaker of the two tests: an origin is called *favoured* at most ([how reliable](methods.md#order-of-branching-arrivals-and-origin-diyabc-random-forest)).
- **"Does not fit" ends the matter for that run.** If no history can reproduce the data, the votes mean nothing: write histories that differ more.
- **It assumes that migration ended soon after each founding.** Steady migration between regions can make the wrong history look best. When the haplotype checks, ψ and DIYABC disagree, suspect one of these first.
- **No dates.** Sizes and times in the simulations are relative to each other.
- **With `--refine_populations`,** DIYABC uses the refined populations. If one you name was left out of them, it uses the original regions and says so.

**Your own histories.** Every run writes the histories it compared to `diyabc/scenarios.txt`. Edit a copy and give it back with `--diyabc_scenarios my_histories.txt` (instead of `--diyabc_source` and `--diyabc_regions`):

```
[populations]
Mainland North South
[scenario North first | Mainland > North > South]
N1 N2 N3
0 sample 1
0 sample 2
0 sample 3
t1-db varNe 3 NF3
t1 merge 2 3
t0-db varNe 2 NF2
t0 merge 1 2
[priors]
N1 N LU[50000,200000,0,0]
...
[conditions]
t1<t0
```

Lines go back in time in DIYABC's own language: `t1 merge 2 3` means population 3 came from population 2, and `varNe 3 NF3` gives it few founders just after. The word before `|` is the claim the votes are counted for; every claim gets the same number of simulations.

**Software.** DIYABC's simulator has no conda package, so the pipeline compiles it once from its source at a fixed commit. Nextflow downloads the source on the machine it runs on; compute nodes need no internet. `--diyabc_simulator /path/to/general` uses a copy you compiled yourself.

### Haplotype checks

These run by default (`--skip_haplotype_checks` to omit) and take minutes. They look for long stretches of genome that are identical within a specimen or shared between two specimens, which few founders leave behind, and answer three questions without any model:

- **Which populations went through a recent crash,** and was it older or younger than the others'?
- **Did several regions go through one crash and then spread, or did each have its own?**
- **Which specimens look wrong?** Far too many heterozygous sites points to two individuals mixed in one DNA extract; very long stretches to an inbred, captive or cultivated one.

What counts as a long stretch depends on the species, so it is read from your data: the shortest length, from 20 kb up, that is rare in the most diverse population. The report says which was used; `--haplotype_length` sets it yourself.

Ages are given relative to each other. `--recombination_rate` (cM per Mb) turns them into generations. Leave it out unless you have a measured rate for your species or a close relative: a tenth of the recombination makes the same stretches about ten times older.

## Choosing the tree (`--topologies`)

GADMA does not search for the tree. It takes it from the order of the populations: **the first one splits off first, and the other two are closest relatives**. `PopA,PopB,PopC` means the tree `(PopA,(PopB,PopC))`; swapping the last two changes nothing. Three populations have three possible trees.

Before any fit, the pipeline reads which of the three trees each set supports straight from its spectrum (`TREE_CHECK`, a few seconds per set). It uses two statistics, each repeated on the block-bootstrap spectra: which pair differs least, and which pair shares most derived alleles. The result is in the report (*Which tree do the data support?*), in `tree_check/` and in the workbook's `Tree_check` sheet.

| `--topologies` | Fits per set of three | Use it when |
|---|---|---|
| `all` (default) | 3 | You want GADMA's likelihood to compare the trees as well. The report says whether its best tree and the tree check agree |
| `supported` | 1 when the check is clear, else 3 | Fits are expensive, and the tree itself is not the question |
| `fixed` | 1, the order in `--pop_sets` | You have the tree from elsewhere. The report warns when the tree check supports another one |

```bash
nextflow run myco-bradshaw/nf-demorigin ... --pop_sets auto --topologies supported
```

- **Clear** means both statistics give the same pair in at least `--tree_min_support` (0.95) of the bootstrap spectra. Without an outgroup (`--ancestral none`) only the first statistic exists. With `--n_bootstrap 0` no tree is ever clear, so all are fitted.
- **Don't read the tree from Fst.** The report lists it, but a bottleneck in one population raises it whatever the tree is.
- **Conflict** means the two statistics disagree. The usual causes are gene flow, and more genotyping errors or DNA damage in one population: those raise its difference from both others, so it looks like the outsider. Check the genotype QC, and compare with a `--transversions_only` run.
- **What you give up** with `supported` or `fixed`: GADMA cannot tell you that the tree is wrong. A wrong tree can still be fitted; watch for migration at its upper limit between two populations the tree keeps apart, and for repeats that disagree.
- **Switching later is cheap.** The fits of the supported tree are the same under `all` and `supported`, so with `-resume` nothing already fitted is repeated.
- **Closest pair with Fst below 0.05:** the report points it out. The split between them is hard to date, and merging the two into one population (`--popmap`) gives a model with fewer weakly determined parameters.
- **A tree gives the order of splits, not the direction of spread.** See [Methods](methods.md#why-three-lines-of-evidence) for how the origin is judged.

**For your methods section.** With one fitted tree per set, say how it was chosen, for example: _"The rooted tree of each population set was determined before model fitting from pairwise differences (dXY) and shared derived alleles (outgroup f3) in the joint site frequency spectrum, with support from 100 block-bootstrap spectra; GADMA was fitted to that tree only, so tree choice was not based on model likelihood."_ `pipeline_info/software_methods.md` has this sentence filled in for your run.

## Speeding up GADMA and checking a running fit

GADMA runs in parallel only across repeats. Each repeat is one single-threaded optimisation, and one model evaluation is never spread over several cores. A GADMA task gets `--gadma_repeats` + 2 CPUs: one per repeat, and two for GADMA's main process and the manager that shares results between repeats (in a 10-repeat fit on a cluster they used about two-thirds of a CPU, which left each repeat at 92%). More CPUs than that don't make a fit faster. Memory used to grow as a fit ran (0.5–0.9 GB per process after 8–46 hours; four 24-repeat fits passed 34 GB after 31–38 hours). Most of that was GADMA's bookkeeping: each improvement copied every evaluation made so far, for every repeat, through its shared results table. `bin/gadma_patched.py` now stores one model per entry and reads one repeat's row (24 repeats with 6,000 evaluations each: 0.03 s and no extra memory per improvement, before 12 s and 0.4 GB), without changing what is fitted. The request is left as it was until long fits confirm the lower need. The task asks for 3.5 GB per repeat + 8 GB (92 GB for 24 repeats), at least 32 GB, doubled on a retry, which restarts the processes from the checkpoint. When the limit kills GADMA's manager process, GADMA exits with status 1, and that is retried too.

What shortens a fit, largest gain first:
- **More repeats in one batch.** A fit is interpreted once `--min_repeats_agree` repeats (3) reach the same best log-likelihood. With too few repeats per batch, a rugged likelihood surface needs further batches, which run one after another. `--gadma_repeats 24` runs 24 at once in about the time of 10, with the default cap (`--gadma_max_repeats 0`, three batches) scaling with it. Keep `--gadma_max_repeats` at least twice `--gadma_repeats` if you set it: below that, no second batch fits under the cap (the pipeline warns).
- **The stopping rule.** The pilot's stopping-rule suggestion (`--gadma_stuck_generations`) cuts stages that have stalled; lower it only to the suggested value.
- **Fewer fits.** `--pop_sets auto` fits every set × 3 topologies. `--topologies supported` fits only the tree the data support, a third of the jobs when every set's tree is clear (see [Choosing the tree](#choosing-the-tree---topologies)); sets chosen for your hypotheses remove whole jobs too.
- **Simpler models.** Sudden size changes only (a file with the line `Only sudden: True`, given as `--gadma_extra_params`), symmetric migration or a smaller `--final_structure` make each evaluation and the search cheaper, but change the models you compare: a scientific choice, not a speed setting.
- **Projections.** An evaluation's cost grows with the spectrum's size, the product of (projected chromosomes + 1) per population. Check it first (`head -1 <work folder>/*.fs`); with small samples the automatic projections are already small, and reducing them gains little.

The bootstrap refits (`GADMA_CI_REFIT`) get one CPU per refit (`--ci_refit_bootstraps`, 20), so they run all at once.

**How far has a fit got?** `scripts/gadma_progress.py` reads a running fit's work folder without touching it:

```bash
python scripts/gadma_progress.py              # every GADMA job of yours in the SLURM queue
python scripts/gadma_progress.py 2803770      # a SLURM job ID
python scripts/gadma_progress.py work/d0/79676a277d99bf3e5521a150df2683
```

For each fit it shows the repeat batch, GADMA's clock since the current attempt started, and for a fit resumed from its checkpoint the total time and number of resumes. Per repeat it shows the model stage out of the total, the evaluations (GADMA restarts this count at each resume), the best log-likelihood from GADMA's own results table, and whether it has finished; then how many repeats agree by the pipeline's own rule. Repeats far apart after a day or two mean the batch will probably end without agreement, so more repeats per batch would have helped. To see each repeat process's CPU and thread use on the node: `srun --jobid <id> --overlap ps -u $USER -o pid,nlwp,pcpu,rss,args`.

## Long runs: checkpoints, retries and the cluster

A GADMA fit can take a day or more, so every fit is **checkpointed**:
- **Temporary files** go to a short folder per task under `$HOME/.demorigin_tmp`, removed when the task ends. A job the cluster kills can leave its folder behind; with no run active, delete `~/.demorigin_tmp` to clear them.
- Every `--gadma_checkpoint_minutes` (15), the GADMA state is copied to `--gadma_checkpoint_dir` (default `<outdir>/gadma_checkpoints/<fit>`). This must be a local or shared disk; object-store outdirs (S3/GCS) are skipped.
- If the job is killed (time limit, pre-emption, node failure, a restarted machine), Nextflow retries it up to `--gadma_max_retries` (3) times. Each retry continues from the checkpoint with GADMA's own resume. The same applies when you rerun the whole pipeline with `-resume`.
- **A renamed fit keeps its progress.** Folders are named after the set, the population order and the model, so writing a set in another order or changing `--topologies` renames its fits. A fit that finds nothing under its own name looks through the folders beside it for the same inputs and copies the match (finished or half done). The log says `this fit was saved under another name`. The old folder is left as it is.
- A checkpoint is reused only when the parameter file, spectrum and GADMA version are unchanged. It is never overwritten by a copy with fewer saved optimisation states.
- **Convergence history survives resumes.** GADMA restarts its per-repeat logs on resume, so before each resume the logs held by the checkpoint are archived. They end up in `<fit>_gadma/resume_history/`, and the convergence plots and stopping-rule suggestion use the whole run. Dotted lines in the plot mark the resumes.
- **Expensive steps are not rerun needlessly.**
  - CPU counts reach GADMA, GADMA_CI and the refit through the environment, not the script, so changing the CPU limit (`resourceLimits`) does not invalidate them under `-resume`.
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
}
process {
    resourceLimits = [ cpus: 32, memory: 120.GB, time: 7.d ]   // the most any one job may ask for
}
EOF
nextflow run myco-bradshaw/nf-demorigin -profile slurm,singularity -c cluster.config \
    -params-file my_params.yml --outdir results -resume
```

Put `slurm_options` in a config or params file, as shown, rather than on the command line: a value that starts with `--` is read as a separate option.

**Nextflow 26.04 and later** read command-line values as text with their new syntax parser: `--gadma_repeats 10` arrives as `"10"`, and `--pilot false` would count as true. The pipeline stops with a message naming such options. Either put numbers and true/false in the params file (YAML or JSON keeps their type), as `demorigin_setup.py` does, or run with `NXF_SYNTAX_PARSER=v1`. Text options such as `--outdir` are unaffected.

**Several partitions (tiered by job length).** `-profile slurm_tiered` sends each job to a partition by how long it runs and moves a job killed for time or memory up one tier on retry, with more memory and time. Name your cluster's three partitions and the hours each may run:

| Tier | Jobs | Example |
|---|---|---|
| short | everything by default: read processing, calling, QC, SFS, structure, origin, report | a one-day partition, 23 h |
| long | every GADMA fit, the CI bootstrap refits, the museum-bias refit; first retry of short jobs | a one-week partition, 143 h |
| unlimited | the Nextflow head job (2 CPUs); later retries of everything | one without a limit, 1440 h |

```bash
sinfo -o "%P %l %m %c"      # your partitions: time limit, MB and CPUs per node
nextflow run myco-bradshaw/nf-demorigin -profile singularity,slurm_tiered -params-file params.yaml \
    --slurm_queues 'short,long,unlimited' --slurm_hours '11,47,720' -resume
```

- Set each tier's hours just under its partition's limit so SLURM accepts the request. A single-partition cluster can use the same name three times.
- It sets CPUs, memory and time per job, and the per-task ceilings (`resourceLimits`: 62 CPUs, 1000 GB, 90 d), which suit nodes of 64 cores. For smaller ones, add a `-c` config with your own `process.resourceLimits`.
- GADMA fits checkpoint, so a fit stopped at the long tier's limit resumes on the unlimited one rather than restarting. They keep `--gadma_max_retries` retries (default 3).
- Exit codes 175–177 are also retried, as well as 104 and 130–145.
- The setup script sets this up when you choose the `tiered` scheme: it asks for the three partitions and their hours, puts them in `params.yaml` with `--slurm_options` (e.g. an account) and `--slurm_queue_size`, and puts the head job on the unlimited partition.
- `conf/clark_slurm.config` is a worked example: Clark University's partitions and node sizes on top of these settings, used with `-profile singularity,clark`. Copy it to keep your own cluster's values in one file.

Run Nextflow itself inside `screen`/`tmux` or a small long-running job. GADMA jobs ask for `--gadma_repeats` + 2 CPUs each. Set the time in `resourceLimits` to your partition's limit: with checkpoints, a fit longer than the limit simply continues in its next attempt.

**Stopping rules:** `--gadma_stuck_generations` (GADMA default 100), `--gadma_global_maxiter` and `--gadma_local_maxiter` are passed to GADMA. Take them from the pilot's suggestion rather than guessing.

## Refining the populations (`--refine_populations`)

An SFS model treats each population as one randomly mating group. A region holding several separately introduced lineages, or related samples, breaks that: the pooled spectrum fits no single-population history, and it pulls ψ/TDOA toward itself. The refinement turns the introductions and the sample QC into population changes for the models. `--refine_populations` takes one of four values:

| Value | What happens |
|---|---|
| `off` (default) | The models use the populations as given. |
| `auto` | The run refines its own populations: once its structure and introductions steps finish, it splits and drops populations, then fits GADMA and ψ/TDOA to the refined ones. Needs those steps, so not with `--pilot`, `--skip_structure` or `--skip_introductions`. |
| a previous run's folder (its `--outdir`) | The same refinement from that run's `introductions_regions.tsv`, `introductions_lineages.tsv` and `sample_qc.tsv`. Use it with `--pilot`, or to avoid waiting for this run's introductions. |
| a samples table (`refined_samples.tsv`) | An earlier refinement, used as it is (the table can be edited by hand). Give `--pop_coords` with the refined populations' coordinates (the `refined_pop_coords.csv` written next to it). |

```bash
# refine inside this run
nextflow run myco-bradshaw/nf-demorigin ... --refine_populations auto --remove_relatives --pop_sets auto
# refine from a finished run, here for a pilot
nextflow run myco-bradshaw/nf-demorigin ... --refine_populations results_run1 --pop_sets auto --pilot
```

The rules:

- **Split:** a region with at least `--refine_split_evidence` (moderate, ≥ 70% bootstrap; or strong, ≥ 95%) for more than one lineage becomes its lineages, `<region>_L1`, `_L2`, … (the labels of *Dating each introduction*). `--refine_keep_regions` never splits a region.
- **Left out of the models:** lineages or regions with fewer than `--refine_min_samples` (3) samples, counting each group of related samples once when `--remove_relatives` is on (as the QC keeps one), and regions named in `--refine_drop_regions`.
- **Coordinates:** a new lineage is placed at the centre of its specimens with `--sample_coords`, otherwise at its region's coordinates (flagged: ψ/TDOA cannot separate populations at one point).
- **Outputs (`refinement/`, for `auto` and a previous run):** `refined_samples.tsv` (one row per sample: original and new population, action, reason), `refined_populations.tsv`, `refined_pop_coords.csv`, `refined_popmap.txt`, and `refined.md`, a readable account of every change.

With a refinement, **GADMA, ψ/TDOA, the diversity cline and the temporal step's populations use the refined populations**. QC, structure, the introductions and the old-specimen analyses keep the original regions, so the introductions of the dropped samples are still reported. The population names change, so use `--pop_sets auto` (or the new names); the run stops if `--pop_sets` or `--origin_pops` name a population that no longer exists, or, for a samples table, if `--pop_coords` lacks a refined one. The report lists every change: a caveat in the summary, a *Population changes in this run* section (with the related samples the QC removed), `report/population_refinement.tsv` and the sheet `Population_refinement`. On the reads route the cline still uses diversity per callable bp: each refined population's per-site diversity, summed over the VCF's SNPs, is divided by the callable length of its original region (callable bp are counted per original population; a subset of a region's samples is callable at least wherever the region is).

The same refinement can be run by hand on a finished run's folder, to look at it before the next run: `python scripts/refine_populations.py --results results --popmap popmap.txt --pop-coords pop_coords.csv --sample-coords sample_coords.csv --out refined/refined` (options `--split-evidence`, `--min-samples`, `--no-remove-relatives`, `--drop-regions`, `--keep-regions`). `--population_refinement <table>` is the older name of `--refine_populations <table>` and still works.

## Power study: can your data answer the question?

`power/` simulates your hypotheses with your sample design and runs the pipeline on every replicate, so you can see what it recovers before you rely on it:

```bash
python power/power_study.py simulate --scenarios power/scenarios.yml --replicates 10 --outdir power_runs \
    --profile slurm,singularity --extra '--gadma_repeats 8'
bash power_runs/run_all.sh          # or submit each line as a job
python power/power_study.py summarize --outdir power_runs
```

- **`power/scenarios.yml`** is a worked example (an introduced species spreading from Asia); copy it and replace the populations, coordinates, design and hypotheses with your own. `threshold_year` is optional. It holds:
  - the sample design: modern samples per population, and the collection year of each historical specimen;
  - missingness (higher for historical specimens) and residual damage errors;
  - the rates used to simulate, and the (deliberately imperfect) rates the analysis assumes;
  - in the example, three hypotheses: Asian origin with the Americas founded after 1492, spreading north to south, and a recent Australian bottleneck; the same with an ancient (pre-human) separation of the Americas; and an American origin.

  Edit the design and parameters to match your collection and the ranges you consider plausible.
- **Historical specimens** are sampled at their collection year, so the simulation contains the temporal structure the models ignore.
- **Scored per replicate:**
  - **topology:** the first-diverging population of each fitted trio;
  - **origin:** the population nearest each origin estimate, ψ and the cline;
  - **dating:** P(after the threshold year) for the focal split, called correct at ≥ 0.95 / ≤ 0.05;
  - **bottleneck:** the estimated founding size of the most bottlenecked population.

  `power_summary.tsv` / `.md` give the per-scenario rates.

**What a first test replicate already showed** (Asian origin, Americas founded 400 years ago with a strong founder event; one trio, minimal GADMA settings, constant-size 1,1,1 model):
- topology and both origin estimates were right;
- the Asia–America split was dated to ~5,400 generations, far older than 1492.

A second replicate under an American origin gave the *same* topology. ψ and the cline correctly placed the origin in North America, and the ancient Asia–America split was dated on the right side of 1492.

A constant-size model cannot represent a founder bottleneck followed by growth, so it explains the bottleneck's drift as a long separation. For dating introductions, fit structures with a founding epoch (`--model_structures '1,1,1;1,2,2'`) and check them with the power study before trusting dates. The pipeline flagged that fit (no CI, not at an optimum, not reproduced), and dates from such fits are now worded conditionally.

One thing the power study makes plain: under both an Asian and an American origin, the trio (Asia, N. America, S. America) has the same rooted topology. Topology alone cannot separate the origin hypotheses; that has to come from where the founder bottlenecks are, from the diversity cline and from ψ.

## Testing

Four layers, also run by `.github/workflows/ci.yml` (Nextflow ≥ 25.10.4):

```bash
python -m pytest tests/unit -q              # unit tests, minutes (bcftools/pysam/msprime tests skip if absent)
bash tests/run_stub_matrix.sh               # stub runs: main switches + inputs that must be rejected
nf-test test tests/default.nf.test          # nf-test pipeline tests (stub): outputs snapshotted, refinement modes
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
- **nf-test (`tests/default.nf.test`)** runs the test profile as a stub and compares its output paths and software versions with `tests/default.nf.test.snap`, then checks `--refine_populations auto` and its refusal with `--pilot`.
- **CI:** lint, unit tests, the stub matrix (on Nextflow 25.10.4 and 26.04) and nf-test run on every push; `nf-core pipelines lint` runs on pull requests. The real run with the truth check runs weekly and on demand.
- **Environments:** `tests/check_consistency.py` also checks that each module's conda environment matches the container environment for its label. Python packages are pinned to exact versions (a dry-run conda solve confirmed each environment resolves).
