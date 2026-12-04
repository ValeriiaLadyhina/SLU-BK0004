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

After running the `dada()` function, you will see an output
similar to the following:

```text
Sample 1 - 7113 reads in 1979 unique sequences.
Sample 2 - 5463 reads in 1477 unique sequences.
Sample 3 - 2914 reads in 904 unique sequences.
Sample 4 - 2941 reads in 939 unique sequences.
Sample 5 - 4765 reads in 1183 unique sequences.
Sample 6 - 6504 reads in 1709 unique sequences.
```

For each sample, DADA2 reports:

- **Number of reads:** the total number of sequencing reads
  remaining after quality filtering and trimming.

- **Number of unique sequences:** the number of distinct
  nucleotide sequences identified among these reads.

For example, in the first sample (F3D0), we have 7113 forward
reads, but only 1979 unique nucleotide sequences. This means
that many sequencing reads have identical nucleotide sequences.

The process of grouping identical sequences together and
recording their abundances is called **dereplication**.

However, not all unique sequences necessarily represent genuine
biological variation. Some sequences may differ from each
other because of sequencing errors.

DADA2 uses the previously estimated error model to determine
which sequence differences are likely to represent genuine
biological variation and which can be explained by sequencing
errors.

Note that the numbers displayed at this stage describe the
input to the denoising process, not the final number of
inferred sequence variants.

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
You should see an output similar to the following:

```text
dada-class: object describing DADA2 denoising results
126 sequence variants were inferred from 1979 input unique sequences.
Key parameters: OMEGA_A = 1e-40, OMEGA_C = 1e-40, BAND_SIZE = 16
```

In our first sample, we initially had 7113 forward reads
representing 1979 unique nucleotide sequences.

After applying the learned sequencing error model,
DADA2 inferred 126 sequence variants.

This means that many of the differences between the
original unique sequences could be explained by
sequencing errors rather than genuine biological variation.

Importantly, this does not mean that we discarded 93.6%
of our sequencing reads. Instead, reads containing
sequencing errors can be assigned to their inferred
original sequences.

The output also displays the key statistical and
sequence alignment parameters used by DADA2.
We will use the default parameters in this practical.

At this stage, the inferred sequence variants represent
only the forward or reverse portion of the amplicon.
We still need to merge the paired-end reads and remove
chimeric sequences to obtain our final ASVs.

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
### 3.7. Merging paired-end reads

Until now, forward and reverse reads have been processed
independently.

We will now merge the corresponding denoised forward and
reverse sequences to reconstruct the complete V4 region
of the 16S rRNA gene.

DADA2 aligns the forward sequence with the reverse
complement of the reverse sequence and checks whether
the overlapping regions agree.

By default, DADA2 requires:

- A minimum overlap of 12 nucleotides.
- No mismatches within the overlapping region.

Read pairs that do not meet these requirements are rejected.

#### 3.7.1. Merge paired-end reads

DADA2 provides the `mergePairs()` function for merging
paired-end reads.

```r
mergers <- mergePairs(
  dadaFs,
  filtFs,
  dadaRs,
  filtRs,
  verbose = TRUE
)
```

The following arguments are used:

| Argument | Description |
| --- | --- |
| `dadaFs` | Denoising results for forward reads |
| `filtFs` | Filtered forward FASTQ files |
| `dadaRs` | Denoising results for reverse reads |
| `filtRs` | Filtered reverse FASTQ files |
| `verbose` | Display additional information during merging |

Examine the information displayed in the terminal.

DADA2 reports the number of read pairs that were
successfully merged in each sample.

#### 3.7.2. Examine the merged sequences

Examine the results for the first sample:

```r
head(mergers[[1]])
```

The output contains information about the merged
sequences and their abundances.

| Column | Description |
| --- | --- |
| `sequence` | Reconstructed nucleotide sequence |
| `abundance` | Number of read pairs assigned to the merged sequence |
| `forward` | Index of the corresponding inferred forward sequence |
| `reverse` | Index of the corresponding inferred reverse sequence |
| `nmatch` | Number of matching nucleotides in the overlap |
| `nmismatch` | Number of mismatches in the overlap |
| `nindel` | Number of insertions and deletions in the overlap |
| `accept` | Whether the merged sequence was accepted |

To make the output easier to examine, display only
the numerical information:

```r
head(mergers[[1]][, -1])
```

#### 3.7.3. Examine the length of merged sequences

Calculate the lengths of the reconstructed amplicons
in the first sample:

```r
table(nchar(mergers[[1]]$sequence))
```

The `nchar()` function calculates the number of
nucleotides in each sequence.

The `table()` function summarises how many entries
have each sequence length.

We expect the reconstructed sequences to have lengths
of approximately 250 bp, corresponding to the V4
region of the 16S rRNA gene.
You should see an output similar to the following:

```text
251 252 253 254
  1  20  80   4
```

The first row represents the lengths of the reconstructed
sequences in base pairs.

The second row represents the number of merged sequence
entries of each length.

In our first sample, the majority of reconstructed sequences
are 253 bp long.

Small differences in sequence length are expected because
the length of the V4 region of the 16S rRNA gene can vary
between microorganisms.

The observed sequence lengths are consistent with the
expected length of the targeted V4 region, suggesting
that the paired-end reads were successfully merged.

However, we still need to examine how many read pairs
were retained during merging.

### 3.8. Construction of the ASV abundance table

After merging forward and reverse reads, we have reconstructed
amplicon sequences and their abundances for each sample.

We will now combine the results from all samples into a
single sequence abundance table.

*An Amplicon Sequence Variant (ASV) is a unique DNA sequence
identified after accounting for sequencing errors. In our
practical, each ASV represents a reconstructed sequence of
the V4 region of the 16S rRNA gene.*

*Unlike Operational Taxonomic Units (OTUs), which group
sequences based on their similarity (typically 97%),
ASVs can distinguish biological sequences that differ
by even a single nucleotide.*

#### 3.8.1. Construct the sequence table

DADA2 provides the `makeSequenceTable()` function to construct
a sequence abundance matrix.

```r
seqtab <- makeSequenceTable(mergers)
```

In this table:

- Rows represent individual samples.
- Columns represent unique reconstructed nucleotide sequences.
- Values represent the number of read pairs assigned to each
  sequence in each sample.
- Zero indicates that a particular sequence was not detected
  in that sample.

#### 3.8.2. Examine the sequence table

Check the dimensions of the generated table:

```r
dim(seqtab)
```

The first number represents the number of samples.

The second number represents the total number of distinct
reconstructed sequences identified across all samples.

Check the sample names:

```r
rownames(seqtab)
```

Examine the first five sequences and their abundances
across all samples:

```r
seqtab[, 1:5]
```

Note that the column names are the actual nucleotide
sequences, which makes the table difficult to display
in the terminal.

For easier visualisation, we can display the abundance
values without the column names:

```r
unname(seqtab[, 1:5])
```

#### 3.8.3. Examine sequence abundances

Calculate the total number of merged read pairs
in each sample:

```r
rowSums(seqtab)
```

Calculate the number of distinct sequences detected
in each sample:

```r
rowSums(seqtab > 0)
```

Calculate the total abundance of each sequence
across all samples:

```r
head(colSums(seqtab))
```

#### 3.8.4. Examine the sequence length distribution

Calculate the lengths of all unique reconstructed
sequences identified across our six samples:

```r
table(nchar(colnames(seqtab)))
```

We expect the majority of sequences to be approximately
253 bp long, corresponding to the V4 region of the
16S rRNA gene.

### 3.9. Identification and removal of chimeric sequences

Chimeric sequences are artificial DNA sequences that can
be generated during Polymerase Chain Reaction (PCR)
amplification.

A chimera contains fragments originating from two different
parent sequences rather than representing an original
biological sequence.

Chimeric sequences may survive quality filtering and
denoising. If they are not removed, they may be incorrectly
identified as genuine Amplicon Sequence Variants (ASVs),
leading to an overestimation of microbial diversity.

#### 3.9.1. Remove chimeric sequences

DADA2 provides the `removeBimeraDenovo()` function to
identify and remove chimeric sequences without requiring
a reference database.

```r
seqtab.nochim <- removeBimeraDenovo(
  seqtab,
  method = "consensus",
  multithread = 2,
  verbose = TRUE
)
```

The following arguments are used:

| Argument | Description |
| --- | --- |
| `seqtab` | Sequence abundance table generated in the previous step |
| `method = "consensus"` | Identify chimeras independently within samples and combine the evidence across samples |
| `multithread` | Number of CPU threads used for processing |
| `verbose` | Display additional information during processing |

#### 3.9.2. Examine the results

Check the dimensions of the sequence abundance table
before and after chimera removal:

```r
dim(seqtab)

dim(seqtab.nochim)
```

Calculate the number of removed chimeric sequences:

```r
ncol(seqtab) - ncol(seqtab.nochim)
```

Calculate the percentage of distinct sequences identified
as chimeras:

```r
round(
  (1 - ncol(seqtab.nochim) / ncol(seqtab)) * 100,
  2
)
```

Calculate the percentage of read pairs retained after
chimera removal:

```r
round(
  sum(seqtab.nochim) / sum(seqtab) * 100,
  2
)
```

Note that the percentage of distinct sequences removed
and the percentage of read pairs removed are different
measurements.

Chimeric sequences are often present at relatively low
abundances. Therefore, removing a large number of
distinct sequences does not necessarily result in
the loss of a large proportion of sequencing reads.

### 3.10. Tracking reads and exporting final results

We have now completed the identification of Amplicon
Sequence Variants (ASVs).

Before proceeding to taxonomic classification, we will
evaluate read retention throughout the DADA2 workflow
and export our final results.

#### 3.10.1. Track reads throughout the analysis

First, create a function that calculates the total
number of reads assigned to inferred sequence variants.

```r
getN <- function(x) sum(getUniques(x))
```

Combine the read counts obtained at different steps
of the analysis into a single table:

```r
track <- cbind(
  out,
  sapply(dadaFs, getN),
  sapply(dadaRs, getN),
  sapply(mergers, function(x) sum(x$abundance)),
  rowSums(seqtab.nochim)
)

colnames(track) <- c(
  "Input",
  "Filtered",
  "Denoised_forward",
  "Denoised_reverse",
  "Merged",
  "Non_chimeric"
)

rownames(track) <- sample.names

track
```

The resulting table contains the following information:

| Column | Description |
| --- | --- |
| Input | Original number of read pairs |
| Filtered | Read pairs retained after quality filtering |
| Denoised_forward | Forward reads retained after denoising |
| Denoised_reverse | Reverse reads retained after denoising |
| Merged | Successfully merged read pairs |
| Non_chimeric | Read pairs retained after chimera removal |

Calculate the percentage of original read pairs retained
after the entire DADA2 workflow:

```r
retention <- round(
  track[, "Non_chimeric"] / track[, "Input"] * 100,
  2
)

track <- cbind(track, Retention_percent = retention)

track
```

#### 3.10.2. Assign ASV identifiers

Currently, the column names of our abundance table
are the actual nucleotide sequences.

To simplify downstream analysis, we will assign
a unique identifier to each ASV.

```r
asv_seqs <- colnames(seqtab.nochim)

asv_ids <- paste0("ASV", seq_along(asv_seqs))

head(asv_ids)
```

Each sequence will now have an identifier, such as
ASV1, ASV2, ASV3, etc.

#### 3.10.3. Export ASV nucleotide sequences

Convert the nucleotide sequences into a DNAStringSet
object using the Biostrings package:

```r
asv_fasta <- DNAStringSet(asv_seqs)

names(asv_fasta) <- asv_ids

asv_fasta
```

Save the sequences in FASTA format:

```r
writeXStringSet(
  asv_fasta,
  filepath = "results/ASVs.fasta"
)
```

This file will be used for taxonomic classification
against the SILVA reference database.

#### 3.10.4. Export the ASV abundance table

Create a copy of the final sequence abundance table
and replace the nucleotide sequences in the column
names with their corresponding ASV identifiers.

```r
asv_table <- seqtab.nochim

colnames(asv_table) <- asv_ids
```

Examine the first five ASVs:

```r
asv_table[, 1:5]
```

Save the final abundance table:

```r
write.table(
  asv_table,
  file = "results/ASV_abundance.tsv",
  sep = "\t",
  quote = FALSE,
  col.names = NA
)
```

It is important that the ASV identifiers in the
abundance table correspond to the identifiers in
the FASTA file.

#### 3.10.5. Save the R objects

Save the final abundance table and nucleotide
sequences as R objects for downstream analysis.

```r
saveRDS(asv_table, "results/ASV_abundance.rds")

saveRDS(asv_fasta, "results/ASVs.rds")
```

#### 3.10.6. Check the generated files

```r
list.files("results")
```

Check that the number of sequences in the FASTA
object corresponds to the number of ASVs in the
abundance table:

```r
length(asv_fasta)

ncol(asv_table)

identical(names(asv_fasta), colnames(asv_table))
```

The last command should return TRUE.

## 4. Taxonomic classification

In the previous section, we used DADA2 to identify Amplicon
Sequence Variants (ASVs) and determine their abundances
across our six samples.

However, at this stage, we only know the nucleotide sequences
of our ASVs and their abundances. We do not yet know which
microorganisms these sequences represent.

Taxonomic classification is the process of assigning
taxonomic identities to nucleotide sequences by comparing
them against previously characterised reference sequences.

For this analysis, we will use:

- **MMseqs2 (Many-against-Many sequence searching)** –
  a bioinformatics tool for fast sequence comparison
  and taxonomic classification.
- **SILVA** – a reference database containing ribosomal RNA
  sequences and their associated taxonomic information.

### How does taxonomic classification work?

Each ASV sequence is compared against reference sequences
in the SILVA database. Based on the sequence matches and
their associated taxonomic information, MMseqs2 assigns
a taxonomic identity to the ASV.

Taxonomic classification can be performed at different
taxonomic levels:

- Domain
- Phylum
- Class
- Order
- Family
- Genus
- Species

When multiple reference sequences provide similarly strong
matches but belong to different taxa, classification may
be performed using their Lowest Common Ancestor (LCA).

*The Lowest Common Ancestor (LCA) is the most specific
taxonomic group shared by the selected matching reference
sequences.*

For example, if an ASV matches reference sequences from
different species belonging to the same genus, the ASV
may be classified at the genus level rather than the
species level.

*Remember that the V4 region of the 16S rRNA gene does
not always provide sufficient information to distinguish
closely related bacterial species.*

### Expected results

At the end of this section, we will have three files:

| File | Information |
| --- | --- |
| `ASVs.fasta` | Nucleotide sequences of individual ASVs |
| `ASV_abundance.tsv` | Abundance of each ASV in each sample |
| Taxonomy table | Taxonomic classification of each ASV |

By combining these files, we will be able to investigate
the taxonomic composition and diversity of microbial
communities in our samples.
### 4.1. Preparing the software environment

We have completed our analysis in R and will now return
to the Bash terminal to perform taxonomic classification.

#### 4.1.1. Exit R

```r
q()
```

When asked whether to save the workspace image,
select `n`, as we have already saved our results.

#### 4.1.2. Check your working directory

Make sure that you are in your personal working directory
for the amplicon sequencing practical.

```bash
pwd
```

Check that the FASTA file containing the ASV sequences
has been generated:

```bash
ls -lh results/ASVs.fasta
```

Count the number of ASVs in the FASTA file:

```bash
grep -c "^>" results/ASVs.fasta
```

*Each sequence in a FASTA file begins with a header
line starting with the `>` symbol. By counting these
lines, we can determine the number of sequences
in the file.*

#### 4.1.3. Create an output directory

Create a separate directory for the results of
taxonomic classification:

```bash
mkdir -p results/taxonomy
```

#### 4.1.4. Load MMseqs2

MMseqs2 is available as a software module on Kebnekaise.

Check the available versions:

```bash
module spider MMseqs2
```

Check the requirements for the version that we
will use in this practical:

```bash
module spider MMseqs2/18-8cc5c
```
The output indicates that we need to load GCC and
OpenMPI before loading MMseqs2.

I suggest starting with a clean module environment:

```bash
module purge
```

```bash
module load GCC/14.3.0
module load OpenMPI/5.0.8
module load MMseqs2/18-8cc5c
```

Check which modules are currently loaded:

```bash
module list
```

Explore the available MMseqs2 commands:

```bash
mmseqs -h
```

*MMseqs2 provides several workflows for sequence searching,
clustering and taxonomic classification. In this practical,
we will use the `easy-taxonomy` workflow.*

### 4.3. Running taxonomic classification

We will use the `easy-taxonomy` workflow in MMseqs2 to
assign taxonomic identities to our ASVs.

Instead of running the analysis directly in the terminal,
we will create and submit a job using the SLURM workload
manager. This allows us to request computational resources
and run the analysis on a compute node.

#### 4.3.1. Prepare the directory structure

Make sure you are in your `P1_Amplicons` working directory:

```bash
pwd
```

Create directories for scripts, taxonomic classification
results and log files:

```bash
mkdir -p scripts
mkdir -p results/taxonomy
mkdir -p results/logs/mmseqs2
```

Your working directory should now have the following structure:

```text
P1_Amplicons/
├── data/
├── metadata/
├── plots/
├── scripts/
└── results/
    ├── ASVs.fasta
    ├── ASV_abundance.tsv
    ├── filtered/
    ├── taxonomy/
    └── logs/
        └── mmseqs2/
```

*It is good practice to separate input data, scripts,
analysis results and log files to keep your analysis
organised and reproducible.*

#### 4.3.2. Create a job-submission script

Create a new Bash script using the `nano` text editor:

```bash
nano scripts/mmseqs_taxonomy.sh
```

Copy the following script into the file:

```bash
#!/bin/bash -l
#SBATCH -A hpc2ncourses2026-021
#SBATCH --job-name=mmseqs_taxonomy
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=00:30:00
#SBATCH --mem=16G
#SBATCH --output=results/logs/mmseqs2/%x_%j.out
#SBATCH --error=results/logs/mmseqs2/%x_%j.err

set -e

echo "=== Job started at: $(date) ==="

# Load required modules
module purge
module load GCC/14.3.0
module load OpenMPI/5.0.8
module load MMseqs2/18-8cc5c

# Define input and output paths
INPUT_FILE="results/ASVs.fasta"
SILVA_DB="/pfs/data/databases/MMseqs2/SILVA/SILVA"
OUTPUT_DIR="results/taxonomy"

# Create output directory
mkdir -p "$OUTPUT_DIR"

# Run taxonomic classification
time mmseqs easy-taxonomy \
    "$INPUT_FILE" \
    "$SILVA_DB" \
    "$OUTPUT_DIR/silva" \
    "$OUTPUT_DIR/tmp" \
    --search-type 3 \
    --lca-mode 3 \
    --tax-lineage 1 \
    --strand 2 \
    --cov-mode 2 \
    -c 0.9 \
    --threads "$SLURM_CPUS_PER_TASK"

echo "=== Job finished at: $(date) ==="
```

Save the script:

- Press `Ctrl + O` to save the file.
- Press `Enter` to confirm the filename.
- Press `Ctrl + X` to exit the editor.

#### 4.3.3. Understanding the job-submission script

**SLURM directives**

The lines starting with `#SBATCH` specify the computational
resources required for the analysis and tell SLURM how to
execute the job.

| Directive | Description |
| --- | --- |
| `-A` | Computational project allocation |
| `--job-name` | Name of the job |
| `--ntasks=1` | Number of computational tasks |
| `--cpus-per-task=4` | Number of CPU cores allocated per task |
| `--time=00:30:00` | Maximum allowed running time |
| `--mem=16G` | Amount of requested RAM |
| `--output` | Location of the standard output log |
| `--error` | Location of the standard error log |

The following placeholders are used in the log filenames:

- `%x` – job name.
- `%j` – job ID assigned by SLURM.

*Unlike analyses where each sample is processed separately,
we do not need a job array here. Our ASVs from all six
samples are stored in a single FASTA file.*

**Loading software modules**

```bash
module purge
module load GCC/14.3.0
module load OpenMPI/5.0.8
module load MMseqs2/18-8cc5c
```

The `module purge` command clears previously loaded
non-sticky modules to reduce potential conflicts between
different software versions.

We then load MMseqs2 and its required dependencies.

**Defining input and output paths**

```bash
INPUT_FILE="results/ASVs.fasta"
SILVA_DB="/pfs/data/databases/MMseqs2/SILVA/SILVA"
OUTPUT_DIR="results/taxonomy"
```

We store the paths to our input file, reference database
and output directory in Bash variables.

This makes the script easier to read, modify and reuse.

**MMseqs2 parameters**

The following arguments are used for taxonomic classification:

| Argument | Description |
| --- | --- |
| `$INPUT_FILE` | Input ASV nucleotide sequences |
| `$SILVA_DB` | SILVA reference database |
| `$OUTPUT_DIR/silva` | Output file prefix |
| `$OUTPUT_DIR/tmp` | Directory for temporary files |
| `--search-type 3` | Nucleotide-to-nucleotide comparison |
| `--lca-mode 3` | Approximate Lowest Common Ancestor (2bLCA) classification |
| `--tax-lineage 1` | Include the taxonomic lineage |
| `--strand 2` | Search both DNA strands |
| `--cov-mode 2` | Calculate alignment coverage relative to the query |
| `-c 0.9` | Require at least 90% query coverage |
| `--threads "$SLURM_CPUS_PER_TASK"` | Use the number of CPU cores requested from SLURM |

*Since our ASVs represent only a short region of the
16S rRNA gene, we require high query coverage rather
than high coverage of the reference sequence.*

**Monitoring job execution**

The following commands allow us to record when the
analysis starts and finishes:

```bash
echo "=== Job started at: $(date) ==="
echo "=== Job finished at: $(date) ==="
```

The `time` command measures the execution time of MMseqs2.

The `set -e` command stops the script if a command fails,
preventing the script from continuing after an error.

#### 4.3.4. Submit the job

Make sure you are in the `P1_Amplicons` working directory
before submitting the job.

```bash
pwd
```

Submit the script to SLURM:

```bash
sbatch scripts/mmseqs_taxonomy.sh
```

After successful submission, you will receive a message
similar to:

```text
Submitted batch job 12345678
```

The number represents your unique job ID.

Check the status of your job:

```bash
squeue -u "$USER" 
```

Common job statuses:

| Status | Meaning |
| --- | --- |
| `PD` | Pending – waiting for computational resources |
| `R` | Running – the analysis is being executed |
| `CG` | Completing – the job is finishing |

Once the job is no longer visible in the queue, check
whether it has completed successfully.

#### 4.3.5. Explore the log files

List the generated log files:

```bash
ls -lh results/logs/mmseqs2/
```

Explore the standard output log:

```bash
less results/logs/mmseqs2/*.out
```

Explore the standard error log:

```bash
less results/logs/mmseqs2/*.err
```

Press `q` to exit `less`.

If you have submitted the job multiple times, select
the log files corresponding to your latest job ID.

The standard output log contains information about the
analysis, including the parameters used and the different
computational steps.

The standard error log may contain error messages,
warnings and execution time.

*The presence of information in the `.err` file does
not necessarily mean that the analysis failed. Some
programs, including the `time` command, write information
to the standard error stream.*

#### 4.3.6. Check computational resource usage

After the job has finished, use `sacct` to check its
final status and computational resource usage:

```bash
sacct -j JOB_ID --format=JobID,State,Elapsed,AllocCPUS,ReqMem,MaxRSS,ExitCode
```

Replace `JOB_ID` with the ID of your submitted job.

| Column | Description |
| --- | --- |
| `JobID` | Unique job identifier |
| `State` | Final status of the job |
| `Elapsed` | Total elapsed execution time |
| `AllocCPUS` | Number of allocated CPU cores |
| `ReqMem` | Requested memory |
| `MaxRSS` | Maximum resident memory usage, typically reported for job steps |
| `ExitCode` | Exit status of the job |

A successfully completed job should have the state
`COMPLETED` and an exit code of `0:0`.

#### 4.3.7. Check the generated output files

After the analysis has completed successfully, explore
the generated taxonomic classification files:

```bash
ls -lh results/taxonomy/
```

We will explore the content and structure of these files
in the next section.

### 4.4. Exploring taxonomic classification results

#### 4.4.1. Understanding the output files

After completing the taxonomic classification, explore
the files generated by MMseqs2:

```bash
ls -lh results/taxonomy/
```

MMseqs2 generates several output files:

| File | Description |
| --- | --- |
| `silva_lca.tsv` | Taxonomic classification of individual ASVs based on the Lowest Common Ancestor (LCA) approach. |
| `silva_report` | Summary of taxonomic assignments across all ASVs in a hierarchical format. |
| `silva_tophit_aln` | Alignment information for the best reference sequence hits. |
| `silva_tophit_report` | Summary of reference sequences identified as top hits and their coverage. |
| `tmp/` | Directory containing temporary files generated during the analysis. |

For our further analysis, we will primarily use the
`silva_lca.tsv` file, which contains the taxonomic
assignment of each ASV.

Explore the first ten lines of the file:

```bash
head results/taxonomy/silva_lca.tsv
```

The file contains five columns without column headers:

| Column | Description | Example |
| --- | --- | --- |
| 1 | ASV identifier | ASV1 |
| 2 | Taxonomic identifier (TaxID) | 43927 |
| 3 | Assigned taxonomic rank | family |
| 4 | Assigned taxonomic name | Muribaculaceae |
| 5 | Complete taxonomic lineage up to the assigned rank | d_Bacteria;p_Bacteroidota;... |

The taxonomic lineage contains prefixes indicating
different taxonomic ranks:

| Prefix | Taxonomic rank |
| --- | --- |
| `d_` | Domain |
| `p_` | Phylum |
| `c_` | Class |
| `o_` | Order |
| `f_` | Family |
| `g_` | Genus |
| `s_` | Species |

Notice that different ASVs may be classified to
different taxonomic ranks.

For example, ASV1 was assigned to the family
Muribaculaceae, whereas ASV5 was assigned to the
genus Bacteroides.

*The Lowest Common Ancestor (LCA) approach assigns
a sequence to a taxonomic group based on the taxonomy
of its relevant reference sequence matches. When the
available evidence does not support a more specific
classification, the sequence may be assigned to a
higher taxonomic rank.*

Count the number of entries in the taxonomy table:

```bash
wc -l results/taxonomy/silva_lca.tsv
```

Compare this number with the number of ASVs in the
original FASTA file:

```bash
grep -c "^>" results/ASVs.fasta
```

Check how many ASVs were assigned to each taxonomic rank:

```bash
cut -f 3 results/taxonomy/silva_lca.tsv | sort | uniq -c
```

Explanation of the commands:

- `cut -f 3` – extracts the third column containing
  the assigned taxonomic rank.
- `sort` – sorts the extracted values.
- `uniq -c` – counts occurrences of each unique value
  in the sorted output.
- `|` – passes the output of one command as input
  to the next command.

#### 4.4.2. Importing taxonomic classification into R

To explore the taxonomic classification results and
combine them with our ASV abundance table, we will
return to the R environment.

Start R using the previously provided container:

```bash
CONTAINER="/proj/nobackup/bioinf2026/metagenomics/P1_Amplicons/containers/dada2.sif"

apptainer exec --cleanenv --bind "$PWD:$PWD" "$CONTAINER" R
```

Check your working directory:

```r
getwd()
list.files("results/taxonomy")
```

Import the taxonomic classification table:

```r
taxonomy <- read.delim(
    "results/taxonomy/silva_lca.tsv",
    header = FALSE,
    sep = "\t",
    quote = "",
    comment.char = "",
    fill = TRUE
)
```

Since the original file does not contain column names,
we will assign them manually:

```r
colnames(taxonomy) <- c(
    "ASV",
    "TaxID",
    "Rank",
    "Taxon",
    "Lineage"
)
```

Explore the imported table:

```r
head(taxonomy)
dim(taxonomy)
```

#### 4.4.3. Importing the ASV abundance table

To investigate the taxonomic composition of individual
samples, we need to combine the taxonomic classification
obtained from MMseqs2 with the ASV abundance table
generated by DADA2.

Import the ASV abundance table:

```r
asv_abundance <- read.delim(
    "results/ASV_abundance.tsv",
    header = TRUE,
    row.names = 1,
    check.names = FALSE
)
```

Explore the dimensions and content of the table:

```r
dim(asv_abundance)
asv_abundance[, 1:5]
```

In this table:

- Rows represent individual samples.
- Columns represent individual ASVs.
- Values represent the number of reads assigned to
  each ASV in each sample.

Check the sample names:

```r
rownames(asv_abundance)
```
#### 4.4.4. Combining taxonomy and ASV abundance

We now have two tables:

- `taxonomy` – taxonomic classification of each ASV.
- `asv_abundance` – the number of reads assigned to
  each ASV in each sample.

To obtain taxonomic information per sample, we need
to combine these two tables using the ASV identifier.

First, transform the ASV abundance table from wide
format into long format:

```r
asv_long <- as.data.frame(as.table(as.matrix(asv_abundance)))

colnames(asv_long) <- c("Sample", "ASV", "Count")

head(asv_long)
```

In the long format, each row represents a combination
of a sample and an ASV.

For example, the original table:

| Sample | ASV1 | ASV2 | ASV3 |
| --- | --- | --- | --- |
| F3D0 | 586 | 120 | 0 |
| F3D7 | 320 | 80 | 45 |

Will be transformed into:

| Sample | ASV | Count |
| --- | --- | --- |
| F3D0 | ASV1 | 586 |
| F3D7 | ASV1 | 320 |
| F3D0 | ASV2 | 120 |
| F3D7 | ASV2 | 80 |
| F3D0 | ASV3 | 0 |
| F3D7 | ASV3 | 45 |

*The numbers in these tables are illustrative.*

Remove entries where the ASV was not detected in
the sample (read count is zero):

```r
asv_long <- subset(asv_long, Count > 0)

head(asv_long)
dim(asv_long)
```

Before combining the tables, check that each ASV
has only one entry in the taxonomy table:

```r
anyDuplicated(taxonomy$ASV)
```

The expected result is `0`, indicating that there
are no duplicated ASV identifiers.

Combine the two tables:

```r
taxonomy_abundance <- merge(
    asv_long,
    taxonomy,
    by = "ASV",
    all.x = TRUE
)
```

Explanation of the arguments:

- `asv_long` – the table containing ASV abundance
  per sample.
- `taxonomy` – the table containing taxonomic
  classification of each ASV.
- `by = "ASV"` – the shared column used to connect
  the two tables.
- `all.x = TRUE` – retains all entries from the
  abundance table, even if a corresponding
  taxonomic assignment is missing.

Explore the combined table:

```r
head(taxonomy_abundance)
dim(taxonomy_abundance)
colnames(taxonomy_abundance)
```

Check that no reads were lost or duplicated when
combining the tables:

```r
sum(asv_abundance)
sum(taxonomy_abundance$Count)
```

These two values should be identical.

Save the combined table:

```r
write.table(
    taxonomy_abundance,
    file = "results/taxonomy/Taxonomy_abundance.tsv",
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)
```

*We now have a single table containing the sample
identifier, ASV identifier, read count and taxonomic
classification of each ASV detected in each sample.*
#### 4.4.5. Extracting individual taxonomic ranks

Currently, the complete taxonomic lineage of each ASV
is stored in a single column (`Lineage`).

To investigate microbial community composition at
different taxonomic levels, we need to extract
individual taxonomic ranks into separate columns.

First, check the existing columns in our table:

```r
colnames(taxonomy_abundance)
```

Explore the taxonomic lineage:

```r
head(taxonomy_abundance$Lineage)
```

Each taxonomic rank is identified by a specific prefix
and separated by a semicolon (`;`).

| Prefix | Taxonomic rank |
| --- | --- |
| `d_` | Domain |
| `p_` | Phylum |
| `c_` | Class |
| `o_` | Order |
| `f_` | Family |
| `g_` | Genus |
| `s_` | Species |

Define a function that extracts a specific taxonomic
rank based on its prefix:

```r
extract_rank <- function(lineage, prefix) {

    # Check whether taxonomic lineage is missing
    if (is.na(lineage)) {
        return(NA_character_)
    }

    # Separate the lineage into individual taxonomic ranks
    ranks <- strsplit(lineage, ";", fixed = TRUE)[[1]]

    # Identify the requested taxonomic rank
    taxon <- ranks[startsWith(ranks, prefix)]

    # Return NA if the requested rank is not available
    if (length(taxon) == 0) {
        return(NA_character_)
    }

    # Remove the prefix from the taxonomic name
    sub(prefix, "", taxon[1], fixed = TRUE)
}
```

*Instead of manually separating the taxonomic lineage
for each ASV, we define a function that can automatically
extract any taxonomic rank.*

Apply the function to extract individual taxonomic ranks:

```r
taxonomy_abundance$Domain  <- sapply(taxonomy_abundance$Lineage, extract_rank, prefix = "d_")
taxonomy_abundance$Phylum  <- sapply(taxonomy_abundance$Lineage, extract_rank, prefix = "p_")
taxonomy_abundance$Class   <- sapply(taxonomy_abundance$Lineage, extract_rank, prefix = "c_")
taxonomy_abundance$Order   <- sapply(taxonomy_abundance$Lineage, extract_rank, prefix = "o_")
taxonomy_abundance$Family  <- sapply(taxonomy_abundance$Lineage, extract_rank, prefix = "f_")
taxonomy_abundance$Genus   <- sapply(taxonomy_abundance$Lineage, extract_rank, prefix = "g_")
taxonomy_abundance$Species <- sapply(taxonomy_abundance$Lineage, extract_rank, prefix = "s_")
```

*The `sapply()` function applies our `extract_rank()`
function to every taxonomic lineage in the table.*

Check the dimensions and column names of the updated table:

```r
dim(taxonomy_abundance)
colnames(taxonomy_abundance)
```

Explore the newly generated columns:

```r
head(taxonomy_abundance[, 8:14])
```

Check which phyla, families and genera were identified
in our samples:

```r
unique(taxonomy_abundance$Phylum)
unique(taxonomy_abundance$Family)
unique(taxonomy_abundance$Genus)
```

Notice that some taxonomic assignments are represented
by `NA` (missing values).

*Not all ASVs can be classified to genus or species
level. However, these ASVs can still provide valuable
information about microbial community composition
at higher taxonomic ranks.*

Save the updated table:

```r
write.table(
    taxonomy_abundance,
    file = "results/taxonomy/Taxonomy_abundance.tsv",
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)
```

**Questions for discussion**

- How many different phyla were identified in our samples?
- Why do some ASVs have missing taxonomic assignments
  at genus or species level?
- Can multiple ASVs belong to the same bacterial genus?
- Can an ASV without a genus-level assignment still
  contribute to phylum-level analysis?

We have now generated a comprehensive table containing
sample identifiers, ASV identifiers, read counts and
taxonomic classification at different taxonomic levels.

This table will be used in the next section to calculate
relative abundances and visualise microbial community
composition across the six samples.

## 5. Microbial community composition

Now that we have obtained taxonomic classification and
read counts for each ASV in each sample, we can investigate
the composition of microbial communities.

We will explore which bacterial groups are present in
the samples, their relative abundance, and how microbial
community composition changes over time.

### 5.1. Calculating relative abundance at phylum level

Different samples may contain different numbers of
sequencing reads. Therefore, comparing raw read counts
between samples can be misleading.

To make samples more comparable, we will calculate
the relative abundance of each bacterial phylum.

*Relative abundance represents the proportion of reads
assigned to a particular taxonomic group relative to
the total number of reads in a sample.*

First, replace missing phylum assignments with
"Unclassified":

```r
taxonomy_abundance$Phylum[
    is.na(taxonomy_abundance$Phylum)
] <- "Unclassified"
```

This allows us to retain reads that could not be
classified at phylum level.

Next, sum the read counts of all ASVs belonging to
the same phylum within each sample:

```r
phylum_abundance <- aggregate(
    Count ~ Sample + Phylum,
    data = taxonomy_abundance,
    FUN = sum
)

head(phylum_abundance)
```

Explanation of the arguments:

- `Count ~ Sample + Phylum` – groups read counts
  by sample and phylum.
- `data` – specifies the input table.
- `FUN = sum` – sums the read counts within each group.

Calculate relative abundance as a percentage:

```r
phylum_abundance$Relative_abundance <-
    phylum_abundance$Count /
    ave(phylum_abundance$Count,
        phylum_abundance$Sample,
        FUN = sum) * 100
```

Relative abundance is calculated as:

$$
\text{Relative abundance (\%)} =
\frac{\text{Reads assigned to a phylum}}
{\text{Total reads in the sample}} \times 100
$$

Explore the resulting table:

```r
head(phylum_abundance)
```

Check that the relative abundances sum to 100%
within each sample:

```r
aggregate(
    Relative_abundance ~ Sample,
    data = phylum_abundance,
    FUN = sum
)
```

Save the resulting table:

```r
write.table(
    phylum_abundance,
    file = "results/Phylum_relative_abundance.tsv",
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)
```

### 5.2. Visualising microbial community composition

One of the most commonly used visualisations in
microbiome studies is a stacked bar plot.

In this plot, each bar represents an individual sample,
and different colours represent different taxonomic
groups. The size of each coloured segment corresponds
to the relative abundance of that taxonomic group.

Load the package required for visualisation:

```r
library(ggplot2)
```

Arrange the samples in chronological order:

```r
phylum_abundance$Sample <- factor(
    phylum_abundance$Sample,
    levels = c(
        "F3D0", "F3D7", "F3D9",
        "F3D141", "F3D142", "F3D143"
    )
)
```

*By default, R may arrange sample names alphabetically.
Using `factor()` allows us to specify the order in
which samples should appear in the plot.*

Create a stacked bar plot:

```r
p_phylum <- ggplot(
    phylum_abundance,
    aes(
        x = Sample,
        y = Relative_abundance,
        fill = Phylum
    )
) +
    geom_col() +
    labs(
        x = "Sample",
        y = "Relative abundance (%)",
        fill = "Phylum",
        title = "Microbial community composition"
    ) +
    theme_bw()
```

Explanation of the plotting functions:

| Function | Description |
| --- | --- |
| `ggplot()` | Defines the input data for visualisation. |
| `aes()` | Specifies which variables are represented in the plot. |
| `x = Sample` | Displays individual samples on the x-axis. |
| `y = Relative_abundance` | Displays relative abundance on the y-axis. |
| `fill = Phylum` | Assigns different colours to different phyla. |
| `geom_col()` | Creates a stacked bar plot from the supplied values. |
| `labs()` | Defines axis labels, legend title and plot title. |
| `theme_bw()` | Applies a clean black-and-white theme. |

Save the resulting plot:

```r
ggsave(
    "plots/Phylum_relative_abundance.png",
    plot = p_phylum,
    width = 10,
    height = 6,
    dpi = 150
)
```

Check that the plot has been generated:

```r
list.files("plots")
```

Download the generated image to your local computer
and explore the microbial community composition.

**Questions for discussion**

- How many different phyla were detected in our samples?
- Which phyla dominate the microbial communities?
- Are the same dominant phyla present in all samples?
- Can you observe differences between early and late
  sampling time points?
- Why do we use relative abundance rather than raw
  read counts when comparing microbial composition?
- Does relative abundance reflect the absolute number
  of bacterial cells in a sample?
- What additional information could we obtain by
  investigating microbial composition at genus level?

*Remember that relative abundance describes the
proportion of sequencing reads assigned to a taxonomic
group, rather than its absolute abundance in the
microbial community.*

*All six samples originate from the same mouse.
Therefore, the observed differences describe temporal
changes within this individual and cannot necessarily
be generalised to the entire mouse population.*
