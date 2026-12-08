## Introduction
Imagine that you have received shotgun metagenomic sequencing data from a research project. The sequencing has been completed, the quality of the reads has been assessed, and low-quality and host-derived sequences have been removed.

You are now ready to investigate the microbial community.

This practical will be divided into three parts, conducted over three days, covering the main stages of shotgun metagenomic analysis:

- **Day 1 — Taxonomic profiling:** Identification of microorganisms present in the samples using Illumina short-read sequencing data.

- **Day 2 — Metagenomic assembly:** Reconstruction of longer genomic sequences (contigs) from short sequencing reads and assessment of assembly quality.

- **Day 3 — Genome annotation:** Structural and functional annotation of the assembled metagenomic sequences to identify genes and investigate their potential biological functions.

Throughout these three days, you will follow a typical bioinformatics research workflow, starting with sequencing reads and progressing towards biological interpretation.

In addition to learning the principles of metagenomic analysis, you will develop practical bioinformatics skills, including software discovery and installation, navigating software documentation, Bash scripting, managing computational resources and troubleshooting common errors.

The aim is not simply to learn how to run specific bioinformatics tools, but to develop the skills and confidence needed to construct your own analytical workflows in future research projects.


## 2. Metagenomic assembly

During the previous practical, we investigated the taxonomic
composition of our samples using Kaiju.

However, short sequencing reads provide limited information
about the genomic organisation and functional potential of
microorganisms.

Our next biological question is:

**Can we reconstruct longer genomic sequences from our
short sequencing reads?**

To answer this question, we will perform metagenomic assembly
using MEGAHIT.

Unlike the previous practical, where we constructed a Bash
script step by step, today you will receive an existing
script containing multiple intentional mistakes.

Your task is to identify these mistakes, correct them and
successfully perform metagenomic assembly.

### Input data

For metagenomic assembly, we will use the same quality-filtered
and host-removed paired-end sequencing reads that we used
for taxonomic profiling during the previous practical.

The input data are located in the shared project directory:

```bash
/proj/nobackup/bioinf2026/metagenomics/Practical_2/data/
```

### 2.1. Exploring MEGAHIT

**1.** Check if we have needed tool on server

Check if the tool is alredy installed

```bash
module spider ...
```

Load tool to the server

```bash
module load...
```
Look on the git page of the tool https://github.com/voutcn/MEGAHIT and get help with the tool 

```bash
tool --help
```
##### *Q1 Find the basic usage of the tool and write the command for PE reads for Sample1**

### 2.2. Debugging a Bash script

#### Part 1 — Finding mistakes (30 minutes)

Work in small groups of 2–3 students.

You will see below a Bash/SLURM script that is intended
to perform metagenomic assembly of Sample1.

Unfortunately, the script contains several mistakes.

Your task is to:

1. Read the script line by line.
2. Identify as many mistakes as possible.
3. Explain why each mistake is a problem.
4. Suggest an appropriate correction.

Pay particular attention to:

- SLURM parameters.
- Software modules and dependencies.
- File and directory paths.
- Bash variables.
- Array indexing.
- Forward and reverse read selection.
- MEGAHIT parameters.
- Computational resource allocation.
- Output directories.
- Logging.

Some mistakes will prevent the script from running,
while others may allow it to run but produce incorrect
results.

The second type of mistake is particularly dangerous
in bioinformatics.

Do not submit the script before correcting it.

##### Bad script

```Bash
#!/bin/bash -l
#SBATCH -A hpc2ncourses2026-012
#SBATCH --job-name=megahit
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:01:00
#SBATCH --array=1-2
#SBATCH --output=logs/megahit/%x_%A_%a.out
#SBATCH --error=logs/megahit/%x_%A_%a.out

module --force purge
module load GCC/13.3.0 Kaiju

# Define directories
DATA_DIR = "/proj/nobackup/bioinf2026/metagenomics/Practical_2/data"
OUTPUT_DIR="results/megahit"

# Create an array of forward read files
R1_FILES=("${DATA_DIR}"/*_R1.fastq)

# Select the input files
R1="${R1_FILES[$SLURM_ARRAY_TASK_ID]}"
R2="${R1/_R2.fastq.gz/_R1.fastq.gz}"

# Extract the dataset name
sample=$(basename "$R1" _R2.fastq.gz)

# Create output directory
mkdir -p "${OUTPUT_DIR}/${sample}"

echo "Dataset: sample"
echo "Forward reads: $R1"
echo "Reverse reads: $R1"
echo "Number of CPUs: $SLURM_CPUS_PER_TASK"
echo "Job started: date"

megahit \
    -1 "$R1" \
    -2 "$R1" \
    -o "${OUTPUT_DIR}/${sample}"
    -t 16

echo "Job finished: $(date)"
```
