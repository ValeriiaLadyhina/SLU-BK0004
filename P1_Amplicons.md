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
## 3. Quality assessment and preprocessing

In this section, we will use [DADA2](https://benjjneb.github.io/dada2/)
(Divisive Amplicon Denoising Algorithm 2), an R package developed
for the analysis of amplicon sequencing data.

DADA2 models sequencing errors and distinguishes biological sequence
variation from sequencing errors, allowing us to identify Amplicon
Sequence Variants (ASVs).

The main steps of the DADA2 workflow are:

1. Quality assessment
2. Read filtering and trimming
3. Learning sequencing error rates
4. Dereplication and ASV inference
5. Merging paired-end reads
6. Chimera removal
7. Generation of an ASV abundance table

### 3.1. Preparing the software environment

For this practical, we have prepared a container containing
R (version 4.5.3), DADA2 (version 1.38.0) and its required dependencies.

You do not need to install any additional software for this part
of the practical.

First, make sure that you are in your `P1_Amplicons` directory:

```bash
cd ~/metagenomics/P1_Amplicons/
pwd
```

Define the path to the container:

```bash
CONTAINER="/proj/nobackup/bioinf2026/metagenomics/P1_Amplicons/containers/dada2.sif"
```

Start an interactive R session inside the container:

```bash
apptainer exec --cleanenv --bind "$PWD:$PWD" "$CONTAINER" R
```

- `apptainer exec` executes a command inside the container.
- `--cleanenv` prevents most host environment variables from
  interfering with the container environment.
- `--bind "$PWD:$PWD"` makes your current working directory
  accessible inside the container.
- `R` starts an interactive R session.

From this point, we will use R commands instead of Bash commands.

Load the required R packages:

```r
library(dada2)
library(ggplot2)
library(Biostrings)
```

Check your working directory and the availability of the input files:

```r
getwd()
list.files("data")
```

### 3.2. Identifying forward and reverse reads

Before starting the analysis, we need to identify the forward (R1)
and reverse (R2) sequencing files and associate them with their
corresponding samples.

```r
# Define the directory containing the sequencing reads
path <- "data"

# Identify forward read files
fnFs <- list.files(path, pattern = "_R1\\.fastq$", full.names = TRUE)

# Extract sample names from forward read filenames
sample.names <- sub("_R1\\.fastq$", "", basename(fnFs))

# Identify corresponding reverse read files
fnRs <- file.path(path, paste0(sample.names, "_R2.fastq"))

# Check that all corresponding reverse read files exist
stopifnot(all(file.exists(fnRs)))

# Create a table showing paired files
samples <- data.frame(
  Sample = sample.names,
  Forward = fnFs,
  Reverse = fnRs
)

# Display the table
samples
```

Check that the forward and reverse reads are correctly paired:

```r
data.frame(
  Sample = sample.names,
  Forward = basename(fnFs),
  Reverse = basename(fnRs)
)
```

Verify that the sample names match:

```r
stopifnot(
  identical(
    sample.names,
    sub("_R2.fastq$", "", basename(fnRs))
  )
)
```

If the sample names match, the last command will return no output.

### 3.3. Quality assessment

Before filtering and trimming sequencing reads, it is important
to assess their quality.

DADA2 provides the `plotQualityProfile()` function, which visualises
the distribution of Phred quality scores at each position along
the sequencing reads.

We will use these quality profiles to select appropriate
filtering and trimming parameters.

Create a directory for the quality assessment results:

```r
dir.create("quality_control", showWarnings = FALSE)
```

Generate quality profiles for forward and reverse reads:

```r
pF <- plotQualityProfile(fnFs)
pR <- plotQualityProfile(fnRs)
```

Since we are working on a remote computing cluster, we will save
the plots as PNG files.

```r
# Save forward read quality profiles
ggsave(
  "quality_control/Forward_quality.png",
  plot = pF,
  width = 12,
  height = 8,
  dpi = 150
)

# Save reverse read quality profiles
ggsave(
  "quality_control/Reverse_quality.png",
  plot = pR,
  width = 12,
  height = 8,
  dpi = 150
)
```

Check that both files have been generated:

```r
list.files("quality_control")
```

Download the two images to your local computer using your
preferred file transfer method and examine the quality profiles.


