# demorigin

Demographic modelling with **GADMA2** plus inference of the **geographic origin and spread** of any species (fungi, plants, animals; haploid, diploid or mixed), for the populations you choose, starting from a **raw** population VCF (QC is built in) — or from reads/BAMs, which it maps and genotypes with **GATK4** first (`--input`). Built with the conventions of the [nf-core](https://nf-co.re) template.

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

Alongside these: population structure and introductions (f-statistics, ADMIXTURE, TreeMix, lineage dating), optional population refinement before the models (`--refine_populations`), a temporal-signal test of the mutation rate, museum-specimen checks, an Excel workbook of every statistic and a MultiQC report of the QC steps.

[![Nextflow](https://img.shields.io/badge/version-%E2%89%A525.10.4-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![nf-core template version](https://img.shields.io/badge/nf--core_template-4.2.2-green?style=flat&logo=nfcore&logoColor=white&color=%2324B064&link=https%3A%2F%2Fnf-co.re)](https://github.com/nf-core/tools/releases/tag/4.2.2)
[![run with singularity](https://img.shields.io/badge/run%20with-singularity-1d355c.svg?labelColor=000000)](https://sylabs.io/docs/)
[![run with conda](https://img.shields.io/badge/run%20with-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/en/latest/)

## Why three lines of evidence

GADMA infers a population tree, sizes, split times and migration rates — but it never places ancestors in space. So "site of origin" is answered by combining:

| Evidence | What it gives | Requirement |
|---|---|---|
| **GADMA topology comparison** | Which population is the first-diverging (ancestral) lineage; timing and direction of splits and gene flow | ≤ 3 populations per set |
| **ψ directionality index + TDOA** (Peter & Slatkin 2013) | A point estimate of the expansion origin with bootstrap CI, and an ordering of populations by distance from it | Polarised alleles (outgroup or INFO/AA), ≥ 3 populations with coordinates |
| **Diversity cline** (serial founder effect) | Location from which heterozygosity declines most steeply | ≥ 3 populations with coordinates |

**How topologies are tested.** GADMA labels populations "most ancient first", and the most recently formed population joins the next split, so label order *is* the topology. For each set of 3 populations the pipeline runs GADMA once per distinct rooted topology (3 runs; swapping labels 2 and 3 gives an equivalent model) and recomputes the log-likelihood of each best model from its demes graph against the same SFS with moments. All runs in a set have the same number of parameters, so ΔlogL is directly comparable (= ΔAIC/2).

The report then checks agreement: is the population nearest the ψ origin also GADMA's ancestral lineage?

## Usage

```bash
# guided: checks the software, asks about your data, writes params.yaml and prints the command to run
python3 scripts/demorigin_setup.py

# direct
# the software comes as prebuilt images, pulled on first use (or -profile conda)
nextflow run myco-bradshaw/nf-demorigin -profile singularity \
    --vcf raw_calls.vcf.gz --popmap popmap.txt --pop_coords coords.csv \
    --outgroup_pop OUTGROUP --pop_sets 'PopA,PopB,PopC' --outdir results

# test on the bundled simulated data
nextflow run myco-bradshaw/nf-demorigin -profile test,singularity --outdir results_test
```

Per-task resource ceilings are set with Nextflow's `process.resourceLimits` in a `-c` config or an institutional profile. Clark University's cluster profile ships with the pipeline (`-profile clark,singularity`), and any profile from [nf-core/configs](https://github.com/nf-core/configs) works too.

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
