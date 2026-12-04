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

  ## 1. Preparation of the working environment

### 1.1. Create your working directory

Before starting the analysis, navigate to your personal working directory within the course project on Kebnekaise.

Check your current location:

```bash
pwd
```

Create a directory for the metagenomics module and a subdirectory for Practical 1:

```bash
mkdir -p metagenomics/P1_Amplicons
```

Navigate to the newly created directory:

```bash
cd metagenomics/P1_Amplicons/
```

### 1.2. Copy the input data

Copy the sequencing data and metadata from the shared course directory into your own working directory:

```bash
cp -r /proj/nobackup/bioinf2026/metagenomics/P1_Amplicons/data/ .
```

```bash
cp -r /proj/nobackup/bioinf2026/metagenomics/P1_Amplicons/metadata/ .
```

- `cp` copies files and directories.
- `-r` allows you to copy directories and their contents recursively.
- `.` represents your current working directory.

> [!IMPORTANT]
> All analyses should be performed in your personal working directory. The shared course directory is read-only for students.

### 1.3. Check your directory structure

Use the following command to check that both directories have been successfully copied:

```bash
ls -lh
```

Your working directory should have the following structure:

```text
metagenomics/
└── P1_Amplicons/
    ├── data/
    └── metadata/
```

## 2. Exploring the input data

Before starting the analysis, it is important to familiarise yourself with the input data, including the number of files, file formats and file sizes.

Navigate to the directory containing the sequencing data:

```bash
cd data/
```

### 2.1. Check the number of files

List the available files:

```bash
ls
```

Count the number of FASTQ files:

```bash
ls *.fastq | wc -l
```

### 2.2. Check the file sizes

Display the individual file sizes in a human-readable format:

```bash
ls -lh
```

Check the total disk space occupied by the sequencing data:

```bash
du -sh .
```

### Questions

1. How many FASTQ files are present in the directory?
2. How many biological samples do these files represent?
3. Why is each sample represented by two FASTQ files?
4. Which sample has the largest FASTQ files?
5. Which sample has the smallest FASTQ files?
6. What is the total size of the sequencing dataset?
7. Why might the file sizes differ between samples?
