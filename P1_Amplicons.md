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
Q1 in Lab Quiz: How many files do you have in the data folder? 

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
samples # check that the forward and reverse reads are correctly paired
```

### 3.3. Quality assessment

Before starting the analysis, create two directories to store
the results and plots generated during this practical.

```r
# Create a directory for analysis results
dir.create("results", showWarnings = FALSE)

# Create a directory for plots
dir.create("plots", showWarnings = FALSE)

# Check the directory structure
list.files()
```

The `dir.create()` function creates a new directory, while
`showWarnings = FALSE` suppresses warnings if the directory
already exists.

Before filtering and trimming sequencing reads, it is important
to assess their quality.

DADA2 provides the `plotQualityProfile()` function, which visualises
the distribution of Phred quality scores at each position along
the sequencing reads.

Generate quality profiles for forward and reverse reads separately:

```r
# Generate quality profiles for forward reads
pF <- plotQualityProfile(samples$Forward)

# Generate quality profiles for reverse reads
pR <- plotQualityProfile(samples$Reverse)
```

Since we are working on a remote computing cluster, we will save
the plots as PNG files using the `ggsave()` function.

```r
# Save forward read quality profiles
ggsave(
  "plots/Forward_quality.png",
  plot = pF,
  width = 12,
  height = 8,
  dpi = 150
)

# Save reverse read quality profiles
ggsave(
  "plots/Reverse_quality.png",
  plot = pR,
  width = 12,
  height = 8,
  dpi = 150
)
```

Check that both files have been generated:

```r
list.files("plots")
```

Download the two images to your local computer and examine
the quality profiles. 

Q2 in Lab Quiz: Describe what do you see on the plots of quality. Is the quality good/bad, smilar between forward and reversed reads, similar in-between different samples? What do you think will be the optimal solution to improve quality of the reads?

### 3.4. Filtering and trimming

Based on the quality profiles generated in the previous section,
we can select appropriate filtering and trimming parameters.

Forward reads maintain relatively high quality throughout most
of their length, while reverse reads show a pronounced decrease
in quality after approximately 150–160 bp.

We will therefore truncate:

- Forward reads at position 240 (removing the last 10 bp).
- Reverse reads at position 160 (removing the last 90 bp).

When selecting truncation parameters for paired-end amplicon
sequencing data, it is important to retain sufficient overlap
between forward and reverse reads for successful merging.

The expected overlap can be calculated as:

**Overlap = Forward read length + Reverse read length - Amplicon length**

For our dataset, assuming an amplicon length of approximately 253 bp:

**Overlap = 240 + 160 - 253 = 147 bp**

This should provide sufficient overlap for merging the paired-end
reads later in the analysis.

#### 3.4.1. Prepare output files

First, create a directory for the filtered sequencing reads:

```r
dir.create("results/filtered", showWarnings = FALSE)
```

Define the paths and names of the output FASTQ files using
the sample names identified earlier:

```r
# Define output files for forward reads
filtFs <- file.path(
  "results/filtered",
  paste0(sample.names, "_R1_filtered.fastq.gz")
)

# Define output files for reverse reads
filtRs <- file.path(
  "results/filtered",
  paste0(sample.names, "_R2_filtered.fastq.gz")
)

# Assign sample names to the output files
names(filtFs) <- sample.names
names(filtRs) <- sample.names
```

Add the output file paths to our existing `samples` table:

```r
samples$Forward_filtered <- filtFs
samples$Reverse_filtered <- filtRs

samples
```

#### 3.4.2. Filter and trim sequencing reads

DADA2 provides the `filterAndTrim()` function for quality
filtering and trimming of sequencing reads.

We will use the filtering parameters recommended in the
[official DADA2 tutorial](https://benjjneb.github.io/dada2/tutorial.html#filter-and-trim).

```r
out <- filterAndTrim(
  samples$Forward,
  filtFs,
  samples$Reverse,
  filtRs,
  truncLen = c(240, 160),
  maxN = 0,
  maxEE = c(2, 2),
  truncQ = 2,
  rm.phix = TRUE,
  compress = TRUE,
  multithread = 2
)
```

The following parameters are used:

| Parameter | Value | Description |
| --- | --- | --- |
| `truncLen` | `c(240, 160)` | Truncate forward and reverse reads at positions 240 and 160, respectively. Reads shorter than the required length are discarded. |
| `maxN` | `0` | Discard reads containing ambiguous nucleotides (N). |
| `maxEE` | `c(2, 2)` | Allow a maximum of two expected sequencing errors per retained forward or reverse read. |
| `truncQ` | `2` | Truncate a read at the first nucleotide with a quality score of 2 or lower. |
| `rm.phix` | `TRUE` | Remove reads matching the PhiX sequencing control. |
| `compress` | `TRUE` | Save filtered FASTQ files in compressed format. |
| `multithread` | `2` | Use two CPU threads. |

#### 3.4.3. Examine the filtering results

The `filterAndTrim()` function returns a table containing
the number of read pairs before and after filtering.

```r
out
```

The output contains two columns:

- `reads.in` — number of read pairs before filtering.
- `reads.out` — number of read pairs retained after filtering.

Calculate the percentage of retained read pairs for each sample:

```r
filtering_stats <- data.frame(
  Sample = sample.names,
  Reads_input = out[, "reads.in"],
  Reads_filtered = out[, "reads.out"]
)

filtering_stats$Retention_percent <- round(
  filtering_stats$Reads_filtered /
  filtering_stats$Reads_input * 100,
  2
)

filtering_stats
```
Q3 in Lab Quiz: How much on average of reads did you loose after quality filtering?

### 3.5. Learning sequencing error rates

Even after quality filtering and trimming, sequencing reads
may contain errors introduced during sequencing.

DADA2 uses a statistical error model to distinguish sequencing
errors from genuine biological sequence variation.

Different sequencing datasets may have different error patterns.
Therefore, DADA2 estimates error rates directly from the
sequencing data being analysed.

The `learnErrors()` function iteratively estimates sequencing
error rates and infers sequence composition until the estimates
converge.

#### 3.5.1. Learn error rates

Since forward and reverse reads have different quality profiles,
we will estimate their error models separately.

```r
# Learn error rates for forward reads
errF <- learnErrors(filtFs, multithread = 2)

# Learn error rates for reverse reads
errR <- learnErrors(filtRs, multithread = 2)
```

- `filtFs` — filtered forward sequencing reads.
- `filtRs` — filtered reverse sequencing reads.
- `multithread` — number of CPU threads used for processing.
- `errF` and `errR` — estimated error models.

During this step, DADA2 reports the number of reads and
nucleotides used to estimate sequencing error rates.

#### 3.5.2. Visualise sequencing error rates

Before proceeding with the analysis, it is important to examine
the estimated error models.

DADA2 provides the `plotErrors()` function for visualising
the relationship between Phred quality scores and sequencing
error rates.

```r
# Visualise error rates for forward reads
pErrF <- plotErrors(errF, nominalQ = TRUE)

# Visualise error rates for reverse reads
pErrR <- plotErrors(errR, nominalQ = TRUE)
```

The argument `nominalQ = TRUE` adds the theoretical error rates
expected from Phred quality scores.

Save the generated plots:

```r
# Save forward read error model
ggsave(
  "plots/Forward_errors.png",
  plot = pErrF,
  width = 12,
  height = 10,
  dpi = 150
)

# Save reverse read error model
ggsave(
  "plots/Reverse_errors.png",
  plot = pErrR,
  width = 12,
  height = 10,
  dpi = 150
)
```

Check that the plots have been generated:

```r
list.files("plots")
```

Download the two images to your local computer and examine
the estimated error rates.

#### 3.5.3. Understanding the error plots

Each panel represents a possible sequencing error.
For example, A2G represents a situation where the original
nucleotide A was incorrectly sequenced as G.

- **X-axis:** Phred quality score — how confident the
  sequencing instrument is that a nucleotide was
  identified correctly.

- **Y-axis:** Probability of a particular sequencing error.
  For example, 0.01 means that this error occurs approximately
  once per 100 nucleotide calls of the original base.
  A logarithmic scale is used to make both high and low
  error probabilities visible.

- **Grey points:** Error frequencies observed by DADA2
  in our sequencing data. Larger points indicate more
  observations.

- **Black line:** The error probability estimated by DADA2
  based on our sequencing data.

- **Red line:** The error probability expected based on
  the Phred quality scores reported by the sequencing
  instrument.

Ideally, error probabilities should decrease as sequencing
quality increases. However, the actual error frequencies
may differ from those expected from the Phred quality scores.

#### Why do we need an error model?

Our sequencing reads may differ from each other for two reasons:

1. Genuine biological differences between DNA sequences.
2. Errors introduced during sequencing.

DADA2 needs to distinguish between these two possibilities.

By learning how frequently different sequencing errors occur
at different quality scores, DADA2 can determine whether an
observed sequence is likely to represent a genuine biological
variant or a sequencing error.

Without this step, sequencing errors could be incorrectly
identified as new Amplicon Sequence Variants (ASVs), leading
to an overestimation of microbial diversity.

#### 3.5.4. Save the error models

Save the estimated error models as R objects so that they
can be reused without repeating the error-learning step.

```r
saveRDS(errF, "results/Forward_error_model.rds")
saveRDS(errR, "results/Reverse_error_model.rds")
```

The `saveRDS()` function saves an R object to a file.
The object can subsequently be restored using `readRDS()`.
### 3.6. Denoising and inference of Amplicon Sequence Variants (ASVs)

After learning the sequencing error rates, we can use the
estimated error models to distinguish genuine biological
sequence variants from sequencing errors.

This process is called **denoising**.

#### 3.6.1. Infer sequence variants

DADA2 provides the `dada()` function for sequence inference.

We will process forward and reverse reads separately,
using their corresponding error models.

```r
# Denoise forward reads
dadaFs <- dada(
  filtFs,
  err = errF,
  multithread = 2
)

# Denoise reverse reads
dadaRs <- dada(
  filtRs,
  err = errR,
  multithread = 2
)
```

The following arguments are used:

| Argument | Description |
| --- | --- |
| `filtFs` / `filtRs` | Filtered and trimmed sequencing reads |
| `err` | Previously estimated sequencing error model |
| `multithread` | Number of CPU threads used for processing |

By default, DADA2 performs sequence inference independently
for each sample.

#### 3.6.2. Examine the denoising results

Inspect the results for the first sample:

```r
# Forward reads
dadaFs[[1]]

# Reverse reads
dadaRs[[1]]
```

The output shows how many sequence variants were inferred
from the original unique sequences.

We can also examine the inferred sequences and their
abundances:

```r
head(getUniques(dadaFs[[1]]))
```

The `getUniques()` function returns the inferred sequences
and the number of reads assigned to each sequence.

#### 3.6.3. Compare the number of inferred sequence variants

Calculate the number of inferred sequence variants for
forward and reverse reads in each sample.

```r
denoising_stats <- data.frame(
  Sample = sample.names,
  Variants_forward = sapply(
    dadaFs, function(x) length(getUniques(x))
  ),
  Variants_reverse = sapply(
    dadaRs, function(x) length(getUniques(x))
  )
)

denoising_stats
```

Save the results:

```r
write.table(
  denoising_stats,
  file = "results/denoising_stats.tsv",
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)
