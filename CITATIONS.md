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

## Software packaging

- [Bioconda](https://pubmed.ncbi.nlm.nih.gov/29967506/): Grüning B. et al. 2018. Bioconda: sustainable and comprehensive software distribution for the life sciences. *Nat. Methods* 15: 475–476, doi:10.1038/s41592-018-0046-7
- [BioContainers](https://pubmed.ncbi.nlm.nih.gov/28379341/): da Veiga Leprevost F. et al. 2017. BioContainers: an open-source and community-driven framework for software standardization. *Bioinformatics* 33: 2580–2582, doi:10.1093/bioinformatics/btx192
- [Singularity](https://pubmed.ncbi.nlm.nih.gov/28494014/): Kurtzer G. M., Sochat V. & Bauer M. W. 2017. Singularity: scientific containers for mobility of compute. *PLoS One* 12: e0177459, doi:10.1371/journal.pone.0177459
