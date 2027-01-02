# demorigin

[![Nextflow](https://img.shields.io/badge/version-%E2%89%A525.10.4-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![nf-core template version](https://img.shields.io/badge/nf--core_template-4.2.2-green?style=flat&logo=nfcore&logoColor=white&color=%2324B064&link=https%3A%2F%2Fnf-co.re)](https://github.com/nf-core/tools/releases/tag/4.2.2)
[![run with singularity](https://img.shields.io/badge/run%20with-singularity-1d355c.svg?labelColor=000000)](https://sylabs.io/docs/)
[![run with conda](https://img.shields.io/badge/run%20with-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/en/latest/)

## Introduction

**demorigin** reconstructs the **demographic history, geographic origin and spread** of a species, for the populations you choose. It fits demographic models with **GADMA2** or **DIYABC Random Forest** and checks them against analyses that need no model. It works for any organism with haploid or diploid genotypes, or a mix of both. Start from a **raw** population VCF, or from reads, BAMs or GVCFs, which it maps and genotypes with **GATK4** first. It is built with the conventions of the [nf-core](https://nf-co.re) template.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/images/nf-demorigin_metro_map_dark.svg">
  <img alt="Metro map of the pipeline: variant calling from reads, VCF quality control, the lines of population analysis, and the report" src="docs/images/nf-demorigin_metro_map_light.svg">
</picture>

Each coloured line is a route through the pipeline, and the four numbered sections below follow the map. Steps marked _(optional)_ are off by default.

## Pipeline summary

### 1. Variant calling from reads (`--input`)

Skip this stage by giving a VCF with `--vcf`. Details: [Starting from reads](docs/usage.md#starting-from-reads-gatk4-variant-calling---input).

1. Index the reference ([`samtools`](https://www.htslib.org/), [`bwa-mem2`](https://github.com/bwa-mem2/bwa-mem2), [`GATK4`](https://gatk.broadinstitute.org/))
2. Trim reads ([`fastp`](https://github.com/OpenGene/fastp)); overlapping pairs of historical specimens are also merged
3. Map reads (`bwa-mem2`). BAMs given in the samplesheet join after this step, with their read groups set (`samtools`)
4. Mark duplicates within each library (`GATK4 MarkDuplicates`), with merged fragments compared by both ends
5. Mapping QC (`samtools stats`) and each sample's DNA-damage profile
6. Mask read ends in samples whose measured damage calls for it
7. Call variants per sample (`GATK4 HaplotypeCaller`). Existing GVCFs join after this step
8. Joint genotyping (`GATK4 GenomicsDBImport`, `GenotypeGVCFs`)

### 2. Polarise alleles and VCF quality control

Both routes meet here. For a VCF you have already filtered, `--skip_qc` goes straight to the final filter. Details: [VCF QC](docs/usage.md#vcf-qc-runs-by-default).

1. Align outgroup genomes or reads ([`minimap2`](https://github.com/lh3/minimap2)) and write the ancestral allele of each SNP ([`bcftools`](https://samtools.github.io/bcftools/)) _(optional: `--outgroup_genomes`)_
2. Site and genotype filters (`bcftools`)
3. Check for mixed or contaminated samples from allele depths
4. Sample QC: missingness, clones, relatedness, mislabelled samples, PCA
5. Final filter, giving one VCF with every SNP and one thinned for linkage (`bcftools`)
6. Callable sites from the GVCFs (reads route only), for absolute units and diversity per base pair
7. Genotype QC (reference bias, diversity) and clonality within populations

### 3. Population models

Several lines of analysis run from the filtered VCF. `--demography` chooses the demographic method: GADMA (default), DIYABC Random Forest, both or none ([how to choose](docs/usage.md#choosing-the-demographic-method)). GADMA infers a population tree, sizes, split times and migration, but it never places ancestors in space, so the origin is judged from [several lines of evidence](docs/methods.md#why-three-lines-of-evidence) together.

| Line                     | Steps                                                                                                                                                                                      | What it tells you                                                                                                   | Turn off with                    |
| ------------------------ | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ | ------------------------------------------------------------------------------------------------------------------- | -------------------------------- |
| **Population structure** | Introductions per region → f-statistics → [`TreeMix`](https://bitbucket.org/nygcresearch/treemix) → [`ADMIXTURE`](https://dalexander.github.io/admixture/) → GADMA2 dating of each lineage | How populations are related and mixed, and whether a region was colonised once or several times                     | `--skip_structure`               |
| **Geographic origin**    | ψ directionality index with TDOA → diversity cline                                                                                                                                         | Where the expansion started. Both need at least 3 populations with coordinates; ψ also needs polarised alleles      | `--skip_origin`                  |
| **Demography, GADMA**    | SFS → tree check → [`GADMA2`](https://github.com/ctlab/GADMA) → model summary → confidence intervals, refitted where needed → museum-date bias                                             | Which population is ancestral, with split times, sizes and gene flow. At most 3 populations per set                 | `--demography none`              |
| **Demography, DIYABC**   | Candidate histories → simulations → [random forest](https://github.com/diyabc) vote → fit check                                                                                            | In which order two or three regions branched off, after how many arrivals and, if asked, from where; hours, no dates  | off unless `--demography diyabc` |
| **Haplotype checks**     | Identical stretches within and between specimens → linkage decay                                                                                                                           | Recent crashes and their relative ages, one shared crash or several, mixed or inbred specimens. No model needed     | `--skip_haplotype_checks`        |
| **Dated specimens**      | Old-specimen sensitivity → temporal signal                                                                                                                                                 | Whether old specimens change the results, and whether collection years give a mutation rate. Needs collection years | leave out the years              |

**Refine populations** _(optional: `--refine_populations`)_ uses the introductions to split regions that hold several lineages, before the origin and demography lines. Details: [Refining the populations](docs/usage.md#refining-the-populations---refine_populations).

### 4. Report

1. `report/demorigin_report.html`: the conclusions, their caveats, maps and figures
2. `tables/demorigin_results.xlsx`: every reported statistic, one sheet per table
3. `multiqc/multiqc_report.html`: read and VCF quality control ([`MultiQC`](https://multiqc.info/)), with software versions

Every output file is described in [Output](docs/output.md).

## Usage

> [!NOTE]
> New to Nextflow? See the [nf-core installation guide](https://nf-co.re/docs/usage/installation). The software comes as prebuilt images, pulled on first use; `-profile conda` works too.

Try it on the bundled simulated data first:

```bash
nextflow run myco-bradshaw/nf-demorigin -profile test,singularity --outdir results_test
```

The guided setup is the easiest start with your own data. From a copy of this repository, it checks the software, asks about your data, writes `params.yaml` and prints the command to run:

```bash
python3 scripts/demorigin_setup.py
```

### What you need

| Input            | Option                                   | Format                                                                                         |
| ---------------- | ---------------------------------------- | ---------------------------------------------------------------------------------------------- |
| Genotypes        | `--vcf`, or `--input` with `--reference` | Multi-sample VCF, or a samplesheet of reads, BAMs or GVCFs and the reference FASTA             |
| Populations      | `--popmap`                               | `sample population`, one line per sample. Built from the samplesheet with `--input`            |
| Coordinates      | `--pop_coords`                           | CSV: `population,latitude,longitude`. Without any, add `--skip_origin`                         |
| Outgroup         | `--outgroup_pop` or `--outgroup_genomes` | Optional. A population in the VCF, or a CSV of genomes or reads                                |
| Collection years | `--sample_years`                         | Optional. CSV: `sample,year`. Taken from the samplesheet with `--input`                        |
| Rates            | `--mutation_rate`, `--generation_time`   | Optional, for dates. Your organism's: [there is no default](docs/usage.md#which-mutation-rate) |

### Start from a VCF

```bash
nextflow run myco-bradshaw/nf-demorigin -profile singularity \
    --vcf raw_calls.vcf.gz --popmap popmap.txt --pop_coords coords.csv \
    --outgroup_pop OUTGROUP --pop_sets 'PopA,PopB,PopC' --outdir results
```

### Start from reads

`samplesheet.csv`, one row per lane, library or BAM:

```csv
sample,population,fastq_1,fastq_2,bam,is_historical,year,library,gvcf,ploidy
S01,PopA,reads/S01_R1.fastq.gz,reads/S01_R2.fastq.gz,,false,2019,,,
S02,PopB,,,bams/S02.bam,true,1904,,,
```

```bash
nextflow run myco-bradshaw/nf-demorigin -profile singularity \
    --input samplesheet.csv --reference reference.fa --pop_coords coords.csv \
    --outgroup_pop OUTGROUP --pop_sets 'PopA,PopB,PopC' --outdir results
```

> [!TIP]
> GADMA fits can take days. Add `--pilot` for [a one-model trial](docs/usage.md#pilot-run-do-this-before-the-full-runs) that reports run time and convergence before the full run, and `--topologies supported` to fit only [the tree your data support](docs/usage.md#choosing-the-tree---topologies) instead of all three.

Per-task resource ceilings are set with Nextflow's `process.resourceLimits` in a `-c` config or an institutional profile. On a SLURM cluster add `-profile slurm` or `slurm_tiered` ([how](docs/usage.md#long-runs-checkpoints-retries-and-the-cluster)); any profile from [nf-core/configs](https://github.com/nf-core/configs) works too, and Clark University's ships with the pipeline (`-profile clark`).

## Documentation

- [Usage](docs/usage.md): inputs, setup, options, containers, the cluster, pilot runs, testing
- [Parameters](docs/parameters.md): every option, its type and default
- [Output](docs/output.md): every output folder and file, and how to read the report
- [Methods](docs/methods.md): how each analysis works and what it assumes, with the validation results
- [CHANGELOG](CHANGELOG.md)

## Credits

demorigin was written by Alexander J. Bradshaw (Clark University).

## Citations

To cite demorigin itself, use the citation in [CITATION.cff](CITATION.cff) (GitHub's "Cite this repository" button gives it as BibTeX or APA). Give the version you ran, which the report and `pipeline_info/` record.

If you use demorigin, please cite the tools and methods it relies on, listed in [CITATIONS.md](CITATIONS.md).

This pipeline uses code and infrastructure developed and maintained by the [nf-core](https://nf-co.re) community, reused here under the [MIT license](https://github.com/nf-core/tools/blob/main/LICENSE).

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).

## License

[MIT](LICENSE)
