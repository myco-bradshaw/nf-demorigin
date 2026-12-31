# myco-bradshaw/nf-demorigin: Citations

## The pipeline

> Bradshaw A. J. demorigin: demographic modelling with GADMA2 and inference of geographic origin and spread. https://github.com/myco-bradshaw/nf-demorigin

## [nf-core](https://pubmed.ncbi.nlm.nih.gov/32055031/)

> Ewels P. A., Peltzer A., Fillinger S., Patel H., Alneberg J., Wilm A., Garcia M. U., Di Tommaso P. & Nahnsen S. 2020. The nf-core framework for community-curated bioinformatics pipelines. *Nat. Biotechnol.* 38: 276–278, doi:10.1038/s41587-020-0439-x

## [Nextflow](https://pubmed.ncbi.nlm.nih.gov/28398311/)

> Di Tommaso P., Chatzou M., Floden E. W., Barja P. P., Palumbo E. & Notredame C. 2017. Nextflow enables reproducible computational workflows. *Nat. Biotechnol.* 35: 316–319, doi:10.1038/nbt.3820

## Methods and tools

- Noskova et al. 2023. GADMA2: more efficient and flexible demographic inference from genetic data. *GigaScience* 12: giad059.
- Noskova et al. 2020. GADMA: Genetic algorithm for inferring demographic history of multiple populations from allele frequency spectrum data. *GigaScience* 9: giaa005.
- Peter & Slatkin 2013. Detecting range expansions from genetic data. *Evolution* 67: 3274–3289.
- Patterson et al. 2012. Ancient admixture in human history. *Genetics* 192: 1065–1093 (f-statistics; tree check).
- Nei & Li 1979. Mathematical model for studying genetic variation in terms of restriction endonucleases. *PNAS* 76: 5269–5273 (pairwise difference, dXY; tree check).
- Hudson, Slatkin & Maddison 1992. Estimation of levels of gene flow from DNA sequence data. *Genetics* 132: 583–589 (Fst; tree check).
- Bhatia et al. 2013. Estimating and interpreting FST: the impact of rare variants. *Genome Res.* 23: 1514–1521 (Fst as a ratio of averages).
- Ramachandran et al. 2005. Support from the relationship of genetic and geographic distance in human populations for a serial founder effect originating in Africa. *PNAS* 102: 15942–15947.
- Jouganous et al. 2017 (moments); Gower et al. 2022 (demes).
- Gutenkunst, Hernandez, Williamson & Bustamante 2009. Inferring the joint demographic history of multiple populations from multidimensional SNP frequency data. *PLoS Genet.* 5: e1000695. [doi:10.1371/journal.pgen.1000695](https://doi.org/10.1371/journal.pgen.1000695) (dadi, with `--engine dadi`).
- Danecek et al. 2021. Twelve years of SAMtools and BCFtools. *GigaScience* 10: giab008. [doi:10.1093/gigascience/giab008](https://doi.org/10.1093/gigascience/giab008) (VCF QC and filtering, samtools/bcftools stats).
- Population structure: Alexander, Novembre & Lange 2009. Fast model-based estimation of ancestry in unrelated individuals. *Genome Res.* 19: 1655–1664. [doi:10.1101/gr.094052.109](https://doi.org/10.1101/gr.094052.109) (ADMIXTURE); Pickrell & Pritchard 2012. Inference of population splits and mixtures from genome-wide allele frequency data. *PLoS Genet.* 8: e1002967. [doi:10.1371/journal.pgen.1002967](https://doi.org/10.1371/journal.pgen.1002967) (TreeMix); Chang et al. 2015. Second-generation PLINK: rising to the challenge of larger and richer datasets. *GigaScience* 4: 7. [doi:10.1186/s13742-015-0047-8](https://doi.org/10.1186/s13742-015-0047-8) (PLINK).
- Collin et al. 2021. Extending approximate Bayesian computation with supervised machine learning to infer demographic history from genetic polymorphisms using DIYABC Random Forest. *Mol. Ecol. Resour.* 21: 2598–2613. [doi:10.1111/1755-0998.13413](https://doi.org/10.1111/1755-0998.13413) (`--demography diyabc`: DIYABC's simulator and abcranger).
- Pudlo et al. 2016. Reliable ABC model choice via random forests. *Bioinformatics* 32: 859–866. [doi:10.1093/bioinformatics/btv684](https://doi.org/10.1093/bioinformatics/btv684) (votes and probability of the winning history).
- McQuillan et al. 2008. Runs of homozygosity in European populations. *Am. J. Hum. Genet.* 83: 359–372. [doi:10.1016/j.ajhg.2008.08.007](https://doi.org/10.1016/j.ajhg.2008.08.007) (haplotype checks: identical stretches within specimens).
- Palamara, Lencz, Darvasi & Pe'er 2012. Length distributions of identity by descent reveal fine-scale demographic history. *Am. J. Hum. Genet.* 91: 809–822. [doi:10.1016/j.ajhg.2012.08.030](https://doi.org/10.1016/j.ajhg.2012.08.030) (haplotype checks: stretch lengths and the age of a crash).
- Baumdicker et al. 2022. Efficient ancestry and mutation simulation with msprime 1.0. *Genetics* 220: iyab229. [doi:10.1093/genetics/iyab229](https://doi.org/10.1093/genetics/iyab229) (museum-bias simulations, power study).
- Li 2018. Minimap2: pairwise alignment for nucleotide sequences. *Bioinformatics* 34: 3094–3100. [doi:10.1093/bioinformatics/bty191](https://doi.org/10.1093/bioinformatics/bty191) (outgroup genomes, `--outgroup_genomes`).
- Ewels, Magnusson, Lundin & Käller 2016. MultiQC: summarize analysis results for multiple tools and samples in a single report. *Bioinformatics* 32: 3047–3048. [doi:10.1093/bioinformatics/btw354](https://doi.org/10.1093/bioinformatics/btw354) (MultiQC report).
- Variant calling (`--input`): Poplin et al. 2018 (GATK HaplotypeCaller / joint genotyping); Vasimuddin et al. 2019 (bwa-mem2); Chen et al. 2018 (fastp).
- Aho, Sagiv, Szymanski & Ullman 1981. Inferring a tree from lowest common ancestors with an application to the optimization of relational expressions. *SIAM J. Comput.* 10: 405–421 (BUILD, used for the cross-trio check).
- Manichaikul et al. 2010. Robust relationship inference in genome-wide association studies. *Bioinformatics* 26: 2867–2873 (KING-robust kinship).
- Agapow & Burt 2001. Indices of multilocus linkage disequilibrium. *Mol. Ecol. Notes* 1: 101–102 (r̄d).
- Baranova et al. 2015. Extraordinary genetic diversity in a wood decay mushroom. *Mol. Biol. Evol.* 32: 2775–2783, doi:10.1093/molbev/msv153 (default mutation rate).
- Hiltunen et al. 2019. Maintenance of high genome integrity over vegetative growth in the fairy-ring mushroom *Marasmius oreades*. *Curr. Biol.* 29: 2758–2765, doi:10.1016/j.cub.2019.07.025 (lower end of the default range: rate per year).
- Rambaut, Lam, Max Carvalho & Pybus 2016. Exploring the temporal structure of heterochronous sequences using TempEst (formerly Path-O-Gen). *Virus Evol.* 2: vew007, doi:10.1093/ve/vew007 (temporal signal).
- Coffman, Hsieh, Gravel & Gutenkunst 2016. Computationally efficient composite likelihood statistics for demographic inference. *Mol. Biol. Evol.* 33: 591–593 (Godambe CIs, CLAIC).

## Software packaging

- [Bioconda](https://pubmed.ncbi.nlm.nih.gov/29967506/): Grüning B. et al. 2018. Bioconda: sustainable and comprehensive software distribution for the life sciences. *Nat. Methods* 15: 475–476, doi:10.1038/s41592-018-0046-7
- [BioContainers](https://pubmed.ncbi.nlm.nih.gov/28379341/): da Veiga Leprevost F. et al. 2017. BioContainers: an open-source and community-driven framework for software standardization. *Bioinformatics* 33: 2580–2582, doi:10.1093/bioinformatics/btx192
- [Singularity](https://pubmed.ncbi.nlm.nih.gov/28494014/): Kurtzer G. M., Sochat V. & Bauer M. W. 2017. Singularity: scientific containers for mobility of compute. *PLoS One* 12: e0177459, doi:10.1371/journal.pone.0177459
