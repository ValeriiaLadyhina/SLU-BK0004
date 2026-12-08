#!/bin/bash -l
#SBATCH -A hpc2ncourses2026-021
#SBATCH --job-name=megahit
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --array=1
#SBATCH --output=logs/megahit/%x_%A_%a.out
#SBATCH --error=logs/megahit/%x_%A_%a.err

set -e

module --force purge
module load GCCcore/13.3.0 MEGAHIT/1.2.9

# Define directories
DATA_DIR="/proj/nobackup/bioinf2026/metagenomics/Practical_2/data"
OUTPUT_DIR="results/megahit"

# Create an array of forward read files
R1_FILES=("${DATA_DIR}"/*_R1.fastq.gz)

# Select the input files
R1="${R1_FILES[$SLURM_ARRAY_TASK_ID-1]}"
R2="${R1/_R1.fastq.gz/_R2.fastq.gz}"

# Extract the dataset name
sample=$(basename "$R1" _R1.fastq.gz)

# Print information about the analysis
echo "Dataset: $sample"
echo "Forward reads: $R1"
echo "Reverse reads: $R2"
echo "Output directory: $OUTPUT_DIR"
echo "Number of CPUs: $SLURM_CPUS_PER_TASK"
echo "Job started: $(date)"

# Run metagenomic assembly
megahit \
    -1 "$R1" \
    -2 "$R2" \
    -o "${OUTPUT_DIR}/${sample}" \
    -t "$SLURM_CPUS_PER_TASK"

echo "Job finished: $(date)"
