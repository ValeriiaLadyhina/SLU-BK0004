# Practical 1. Amplicon sequencing: Taxonomic profiling of microbial communities

## Introduction

Amplicon sequencing is a widely used approach for investigating the composition and diversity of microbial communities. By targeting specific genetic markers, such as the 16S rRNA gene, we can investigate which microorganisms are present in a sample without sequencing their entire genomes.

During this practical, you will analyse 16S rRNA amplicon sequencing data, starting with raw paired-end sequencing reads and progressing towards taxonomic profiling and visualisation of microbial community composition.

## Dataset

All input data required for this practical are available on the Kebnekaise HPC cluster in the following shared directory:

`/proj/nobackup/bioinf2026/metagenomics/P1_Amplicons/`

The directory contains two main subdirectories:

- **`data/`** – raw paired-end 16S rRNA amplicon sequencing data in FASTQ format.
- **`metadata/`** – supporting information about the samples, experimental design and mock microbial community.

In this practical, we will use a publicly available dataset from the [mothur MiSeq Standard Operating Procedure (SOP)](https://mothur.org/wiki/MiSeq_SOP). The dataset contains sequences targeting the V4 region of the 16S rRNA gene, generated using the Illumina MiSeq sequencing platform.

We will analyse a subset of seven samples:

- Three fecal samples collected from a mouse at early sampling occasions.
- Three fecal samples collected from the same mouse at later sampling occasions.
- One mock microbial community with a known composition, serving as a positive control.

The original dataset is available on [Zenodo](https://zenodo.org/records/800651).

## Aim of the practical

The aim of this practical is to introduce the main steps of amplicon sequencing data analysis and demonstrate how raw sequencing reads can be transformed into biologically interpretable information about microbial communities.

## Learning outcomes

After completing this practical, you should be able to:

- Understand the main steps of an amplicon sequencing analysis workflow.
- Explain the importance of quality filtering, denoising and chimera removal.
- Understand the concept of amplicon sequence variants (ASVs).
- Assign taxonomy to ASVs using a reference database.
- Generate and interpret microbial abundance tables.
- Visualise the taxonomic composition of microbial communities.
- Calculate and interpret basic microbial diversity metrics.
- Critically evaluate the results and limitations of amplicon-based taxonomic profiling.
