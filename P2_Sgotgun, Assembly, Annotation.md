# Practical 2. Shotgun metagenomics and genome annotation

## Introduction

Imagine that you have received shotgun metagenomic sequencing
data from a research project. The sequencing has been completed,
the quality of the reads has been assessed, and low-quality
and host-derived sequences have been removed.

You are now ready to investigate the microbial community.

This practical will be divided into three parts, conducted
over three days, covering the main stages of shotgun
metagenomic analysis:

- **Day 1 — Taxonomic profiling:** Identification of
  microorganisms present in the samples using Illumina
  short-read sequencing data.

- **Day 2 — Metagenomic assembly:** Reconstruction of longer
  genomic sequences (contigs) from short sequencing reads
  and assessment of assembly quality. 

- **Day 3 — Genome annotation:** Structural and functional
  annotation of the assembled metagenomic sequences to
  identify genes and investigate their potential biological
  functions.

Throughout these three days, you will follow a typical
bioinformatics research workflow, starting with sequencing
reads and progressing towards biological interpretation.

In addition to learning the principles of metagenomic
analysis, you will develop practical bioinformatics skills,
including software discovery and installation, navigating
software documentation, Bash scripting, managing
computational resources and troubleshooting common errors.

The aim is not simply to learn how to run specific
bioinformatics tools, but to develop the skills and
confidence needed to construct your own analytical
workflows in future research projects.

---

## 1. Taxonomic profiling DAY 1

Our first biological question is:

**Which microorganisms are present in our samples?**

To answer this question, we need to perform taxonomic profiling.

### 1.1. Choosing an appropriate bioinformatics tool

One of the first steps in developing a bioinformatics workflow
is identifying a suitable analytical tool.

There are often multiple tools available for answering the
same biological question. However, these tools may differ in:

- The underlying computational algorithms.
- The reference databases they use.
- Their sensitivity and specificity.
- The taxonomic resolution they provide.
- Their computational requirements.
- The types of sequencing data they support.
- The format of their output.

How do we decide which tool to use?

In a real research project, you might:

- Search the scientific literature for relevant studies.
- Read benchmarking studies comparing different tools.
- Discuss available approaches with experienced colleagues.
- Investigate which tools have been used for similar datasets.
- Test several tools on a subset of your own data.
- Evaluate their performance using a mock community with
  known taxonomic composition, when available.

There is rarely one universally best bioinformatics tool.
The most appropriate choice depends on your research question,
the characteristics of your data and the available
computational resources.

Furthermore, different tools may produce different results
when analysing exactly the same dataset.

Agreement between tools can increase our confidence in the
results, but it does not necessarily mean that the results
represent the biological ground truth.

During the lectures, you were introduced to several tools
for taxonomic profiling of shotgun metagenomic data,
including tools based on different classification strategies.

Today, we will work with **Kaiju**, a taxonomic classification
tool that uses protein-level sequence comparisons to classify
metagenomic sequencing reads.

### 1.2. Checking software availability

Now that we have selected a tool, our next question is:

**How can we access and run this software?**

When working on an established high-performance computing
(HPC) system, many commonly used bioinformatics tools may
already be installed and maintained by system administrators.

Before attempting to install any software yourself, it is
therefore a good idea to check whether the tool is already
available on the server.

On Kebnekaise, software is organised using an environment
module system.

When working on an HPC system, the following commands
are useful for discovering and managing software.

| Command | Description |
|---|---|
| `module spider` | List all software modules discoverable on the system. |
| `module spider Kaiju` | Search for a specific tool and its available versions. |
| `module keyword taxonomy` | Search for modules associated with a particular keyword. |
| `module avail` | List modules available in the current software environment. |
| `module list` | List currently loaded modules. |
| `module load Kaiju/version` | Load a specific software version. |
| `module unload Kaiju` | Unload a specific software module. |
| `module purge` | Unload all modules that are not protected from removal. |
| `module show Kaiju/version` | Display module configuration and environment variables. |
| `module help Kaiju/version` | Display additional information about a module, if provided. |

Start the session on the server **Working Directory set to /proj/nobackup/bioinf2026 !** 

To search for kaiju run

```bash
module spider kaiju
```
 Now you will see descirption og the tool, needed modules additionally to it, homepage.
 
 Try to load module

```bash
module load Kaiju
```
You will get an error message - read it and try to reload module in a correct way.

```bash
module load GCC/13.3.0 Kaiju # This shopuld work correctly
```

### What if the required software is not available? FYI! You don't need to test it now.

If you cannot find the required tool on the server, or if
the available version is outdated, you can either contact
the system administrators and request an installation or
install the software yourself.

Before installing any software, consult its official
documentation or GitHub repository.

The following examples are provided for information only
(FYI), using Kaiju as an example. You do not need to
perform these installations during the practical.

#### Option 1. Installation using Conda/Bioconda

Conda is a package and environment management system,
while Bioconda is a channel dedicated to bioinformatics
software.

```bash
# Create an environment and install Kaiju
conda create -n kaiju_env -c conda-forge -c bioconda \
    --strict-channel-priority kaiju

# Activate the environment
conda activate kaiju_env

# Check the installation
which kaiju
kaiju -h
```

Conda automatically manages the required software
dependencies.

#### Option 2. Installation from source using GitHub

Software can also be downloaded directly from its GitHub
repository and compiled locally.

```bash
# Download the source code
git clone https://github.com/bioinformatics-centre/kaiju.git

# Navigate to the source directory
cd kaiju/src

# Compile the software
make

# Add Kaiju to your PATH
export PATH="$(realpath ../bin):$PATH"

# Check the installation
kaiju -h
```

This approach requires the necessary compilers and
software dependencies to be available.

Official documentation:
https://github.com/bioinformatics-centre/kaiju

#### Other installation methods

Other commonly used approaches include:

- **Mamba** — a Conda-compatible package manager.
- **Docker** — software distributed in containers.
- **Apptainer (Singularity)** — containers commonly used
  on HPC systems.
- **Precompiled binaries** — ready-to-use executable files.

The choice of installation method depends on the software,
server configuration and available permissions.

**Remember:** Installing a tool does not necessarily mean
that it is ready to use. Many bioinformatics tools,
including Kaiju, also require reference databases, the description how to install and ehich database is usually available either on git or homepage.

### 1.3. Understanding software versions and dependencies

Different versions of the same bioinformatics tool may
have different features, parameters, dependencies and
computational requirements.

Before using a tool, it is good practice to check its
version and explore the available parameters.

#### Checking the software version

```bash
kaiju --version
```

Note that not all tools support the `--version` option.
Some display version information in their help message.

#### Exploring available parameters

Most command-line tools provide a basic help message:

```bash
kaiju -h
```

Other commonly used options are:

```bash
tool --help
tool -h
tool -v
```

The help message usually provides information about:

- Required and optional parameters.
- Input and output files.
- Default settings.
- Computational requirements, such as the number of threads.

#### Where to find additional help?

The command-line help message may not provide enough
information to fully understand the software.

Additional information can usually be found through:

- **Official software website** — general information,
  documentation and tutorials.
- **GitHub repository (README)** — installation instructions,
  dependencies, parameters and examples.
- **GitHub Issues** — reported errors, known limitations
  and solutions to common problems. You can also ask
  questions directly to the developers or community.
- **Scientific publications** — information about the
  underlying algorithm, validation and performance.

For Kaiju, explore the following resources:

- Official website: https://kaiju.binf.ku.dk/
- GitHub: https://github.com/bioinformatics-centre/kaiju
- GitHub Issues: https://github.com/bioinformatics-centre/kaiju/issues

Before reporting a problem or asking a question, check
whether someone has already encountered a similar issue.

**Good practice:** Always record the software version
used in your analysis, as this is important for
reproducibility.
### 1.4. Preparing the working environment

Before starting the analysis, we need to organise our
working environment and obtain the input sequencing data.

#### 1.4.1. Create your working directory

Navigate to your personal home directory:

```bash
cd ~
```

Create a directory for Practical 2:

```bash
mkdir -p metagenomics/Practical2
cd metagenomics/Practical2
```

Create the following subdirectories:

```bash
mkdir -p results logs scripts
```
This time, we will not create a separate `data/` directory
or copy the input sequencing files into our personal
directories. Instead, we will access the input data
directly from the shared course directory to reduce
unnecessary disk space usage on the server.

#### 1.4.2. Exploring the input sequencing data

The sequencing data for this practical are available
in the shared course directory.

```bash
ls -lh /proj/nobackup/bioinf2026/metagenomics/Practical_2/data/
```

You should see four FASTQ files corresponding to two
paired-end sequencing datasets (Sample1 and Sample2).

Each dataset consists of two files: forward reads (R1)
and reverse reads (R2).

Check the size of each input file:

```bash
du -sh /proj/nobackup/bioinf2026/metagenomics/Practical_2/data/*
```

Check the total size of the input data:

```bash
du -sh /proj/nobackup/bioinf2026/metagenomics/Practical_2/data/
```

The wildcard `*` matches zero or more characters.

For example, to display only files belonging to Sample1:

```bash
ls -lh /proj/nobackup/bioinf2026/metagenomics/Practical_2/data/Sample1*
```
Since the files are zipped to read them you use commant zcat

```bash
zcat /proj/nobackup/bioinf2026/metagenomics/Practical_2/data/Sample1_R1.fastq.gz | head
```
Shows you top 10 rows of file

```bash
zcat /proj/nobackup/bioinf2026/metagenomics/Practical_2/data/Sample1_R1.fastq.gz | wc -l
```
WIll show number of lines - the number of reads in the file in this case is number of line/4 - since eacxh read has 4 lines.

#### 1.4.3. Reference database

Earlier, we discussed that Kaiju requires a reference
database to perform taxonomic classification.

For this practical, the `refseq_nr` database
(version 2026-09-16) has already been downloaded
and prepared for you.

Database information:
https://bioinformatics-centre.github.io/kaiju/downloads.html

Explore the database directory:

```bash
ls -lh /proj/nobackup/bioinf2026/metagenomics/Practical_2/kaiju_db/
```

Identify the following files:

| File | Purpose |
|---|---|
| `kaiju_db_refseq_nr.fmi` | Indexed protein reference database |
| `nodes.dmp` | NCBI taxonomic hierarchy |
| `names.dmp` | NCBI taxonomic names |

### 1.5. Running taxonomic classification with Kaiju

We now have everything required to perform taxonomic
classification: software, sequencing data and a
reference database.

Our next task is to prepare a SLURM script that will
allow us to analyse our sequencing datasets.

#### 1.5.1. Understanding the Kaiju command

Before writing a script, we need to understand how
to run the software and which parameters are required.

Explore the Kaiju help message:

```bash
kaiju -h
```

Visit the official documentation:

https://github.com/bioinformatics-centre/kaiju

Find the parameters that allow you to specify:

- The reference database.
- The taxonomic hierarchy file.
- Forward sequencing reads.
- Reverse sequencing reads.
- The output file.
- The number of computational threads.
- The classification mode.

A general Kaiju command for paired-end sequencing
data looks like this:

```bash
kaiju \
    -t nodes.dmp \
    -f database.fmi \
    -i forward_reads.fastq.gz \
    -j reverse_reads.fastq.gz \
    -o output.kaiju.out \
    -z 8 \
    -a greedy
```

| Parameter | Description |
|---|---|
| `-t` | Taxonomic hierarchy file |
| `-f` | Indexed protein reference database |
| `-i` | Forward sequencing reads |
| `-j` | Reverse sequencing reads |
| `-o` | Output file |
| `-z` | Number of CPU threads |
| `-a` | Classification mode |

The backslash (`\`) at the end of each line allows
us to split a long command across multiple lines,
making it easier to read.

There must be no spaces after the backslash.

We could now write a script to run Kaiju for our first
dataset and then create another script for the second one.

```bash
kaiju \
    -t /proj/nobackup/bioinf2026/metagenomics/Practical_2/kaiju_db/nodes.dmp \
    -f /proj/nobackup/bioinf2026/metagenomics/Practical_2/kaiju_db/kaiju_db_refseq_nr.fmi \
    -i /proj/nobackup/bioinf2026/metagenomics/Practical_2/data/Sample1_R1.fastq.gz \
    -j /proj/nobackup/bioinf2026/metagenomics/Practical_2/data/Sample1_R2.fastq.gz \
    -o results/Sample1.kaiju.out \
    -z 8 \
    -a greedy
```
However, as you may remember, bioinformaticians are lazy
(in a good way!). We prefer to automate repetitive tasks
rather than rewrite the same script for each sample.

Manually modifying scripts is not only time-consuming
but also increases the risk of introducing errors,
such as incorrect file names, paths or parameters.

Imagine that instead of two datasets, we had 100 or
even 1,000!

To avoid this, we will make our script more flexible
and reusable by introducing Bash variables, arrays
and SLURM job arrays.

Our goal is to write a single script that automatically
identifies the input files, matches forward and reverse
reads, extracts sample names and processes multiple
datasets without manually modifying the script for
each sample.

#### 1.5.2. Understanding SLURM parameters

As we are working on a shared high-performance computing
(HPC) system, we need to request computational resources
before running our analysis.

SLURM is a workload manager that allocates computational
resources, schedules jobs and monitors their execution.

Before submitting a job, we need to consider:

- Which computational project should be used?
- How many CPU cores are required?
- How much RAM is required?
- How long will the analysis take?
- How many datasets do we need to analyse?
- Where should the log files be stored?

##### Creating a SLURM script

Make sure that you are in your `Practical2/` directory.

Create a new Bash script using the nano text editor:

```bash
nano scripts/kaiju.sh
```

Every Bash script should start with a shebang:

```bash
#!/bin/bash -l
```

This specifies that the script should be executed using
Bash as a login shell.

Next, we need to define our SLURM parameters.

```bash
#SBATCH -A hpc2ncourses2026-021
#SBATCH --job-name=kaiju
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=190G
#SBATCH --time=01:00:00
#SBATCH --array=1-2%1
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
```

##### Understanding SLURM directives

| Parameter | Description |
|---|---|
| `-A` | Computational project to which resource usage is charged. |
| `--job-name` | Name of the computational job. |
| `--nodes` | Number of computational nodes requested. |
| `--ntasks` | Number of computational tasks. |
| `--cpus-per-task` | Number of CPU cores allocated to each task. |
| `--mem` | Amount of RAM requested per node. |
| `--time` | Maximum allowed execution time (HH:MM:SS). |
| `--array` | Allows multiple datasets to be processed using the same script. |
| `--output` | Location of the standard output log file. |
| `--error` | Location of the standard error log file. |

##### Understanding CPUs, tasks and nodes

These parameters are related but represent different
computational concepts.

- A **node** is an individual computer within an HPC cluster.
- A **task** usually represents an individual process.
- A **CPU core** is a computational resource that can
  execute instructions.
- A **thread** is a unit of execution within a process.

Kaiju is a multithreaded application. Therefore, for
each dataset, we request one task with multiple CPU cores.

##### Understanding memory requirements

RAM requirements depend on the software, input data,
reference database and selected parameters.

In the case of Kaiju, a substantial proportion of RAM
is required to load the reference database.

Visit the official database download page:

https://bioinformatics-centre.github.io/kaiju/downloads.html

Find the RAM requirements for the database that we are
using in this practical.

SLURM provides two different ways to request RAM:

- `--mem` — total memory requested per computational node.
- `--mem-per-cpu` — memory requested per allocated CPU.

For example, if we request 8 CPUs:

- `--mem=6G` provides 6 GiB of RAM on one node.
- `--mem-per-cpu=6G` provides 48 GiB of RAM.

These two parameters should not be used together.

##### Understanding job arrays

We have two paired-end sequencing datasets.

Instead of writing two separate scripts, we can use
a SLURM job array:

```bash
#SBATCH --array=1-2%1
```

This creates two array tasks:

- Array task 1 — processes the first dataset.
- Array task 2 — processes the second dataset.

The `%1` limits execution to one array task at a time,
reducing simultaneous RAM usage.

Each array task will have its own identifier, accessible
within the script through the following variable:

```bash
$SLURM_ARRAY_TASK_ID
```

We will use this variable later to select the
corresponding input files.

##### Understanding log file names

SLURM provides several placeholders that can be used
when naming log files.

| Placeholder | Description |
|---|---|
| `%x` | Job name |
| `%j` | Job ID |
| `%A` | Main array job ID |
| `%a` | Array task ID |

For example, if our job name is `kaiju` and the main
array job ID is `123456`, the following log files
will be created:

```text
logs/
├── kaiju_123456_1.out
├── kaiju_123456_1.err
├── kaiju_123456_2.out
└── kaiju_123456_2.err
```

Log files are particularly important for identifying
errors, monitoring progress and troubleshooting failed jobs.

The `logs/` directory must exist before submitting
the job.

#### 1.5.3. Introduction to Bash variables

Instead of repeatedly writing long paths and file names,
we can store this information in variables.

A variable is a named location used to store information
that can be accessed and reused throughout a script.

```bash
DATA_DIR="/proj/nobackup/bioinf2026/metagenomics/Practical_2/data"
DB_DIR="/proj/nobackup/bioinf2026/metagenomics/Practical_2/kaiju_db"
OUTPUT_DIR="results"
```

**Important principles:**

- There should be no spaces before or after the `=` sign.
- Variable names are case-sensitive.
- `$` is used to access the value stored in a variable.
- `${}` explicitly defines the boundaries of a variable name.
- Double quotation marks protect paths containing spaces
  and allow variable expansion.

For example, try:

```bash
echo "$DATA_DIR"
echo "${DB_DIR}/nodes.dmp"
```

We can now use these variables instead of repeatedly
writing the full paths.

#### 1.5.4. Wildcards and Bash arrays

We have two paired-end sequencing datasets in our
shared data directory.

How can we automatically identify all forward read files?

First, we can use a wildcard (`*`):

```bash
ls "${DATA_DIR}"/*_R1.fastq.gz
```

The `*` matches any number of characters preceding
the suffix `_R1.fastq.gz`.

Instead of simply displaying these files, we can store
their paths in a Bash array:

```bash
R1_FILES=("${DATA_DIR}"/*_R1.fastq.gz)
```

An array is a variable that can store multiple values.

Unlike an ordinary variable, an array is defined using
parentheses `()`.

We can display all elements of the array:

```bash
echo "${R1_FILES[@]}"
```

We can also check how many elements are stored:

```bash
echo "${#R1_FILES[@]}"
```

Bash arrays use zero-based indexing, meaning that
the first element has index 0 rather than 1.

```bash
echo "${R1_FILES[0]}"
echo "${R1_FILES[1]}"
```

Our array should contain:

| Array index | File name |
|---|---|
| 0 | Sampe1_R1.fastq.gz |
| 1 | Sample2_R1.fastq.gz |

#### 1.5.5. Connecting Bash arrays with SLURM job arrays

Earlier, we defined the following SLURM parameter:

```bash
#SBATCH --array=1-2%1
```

SLURM will execute the same script twice, assigning
a different task ID to each execution.

The current task ID is stored in the automatically
generated SLURM variable:

```bash
$SLURM_ARRAY_TASK_ID
```

However, our SLURM array starts at 1, while our Bash
array starts at 0.

Therefore, we need to subtract 1 from the SLURM
array task ID.

```bash
R1="${R1_FILES[$SLURM_ARRAY_TASK_ID-1]}"
```

| SLURM task ID | Calculation | Bash array index |
|---|---|---|
| 1 | 1 - 1 | 0 |
| 2 | 2 - 1 | 1 |

In this way, each SLURM array task automatically
selects a different forward read file.

#### 1.5.6. Identifying the corresponding reverse reads

Now that we have identified the forward reads,
how can we find the corresponding reverse reads?

Our file names follow a consistent naming convention:

```text
Sample1_R1.fastq.gz
Sample1_R2.fastq.gz
```

The only difference is the R1/R2 suffix.

We can use Bash string substitution:

```bash
R2="${R1/_R1.fastq.gz/_R2.fastq.gz}"
```

The general syntax is:

```bash
${variable/pattern/replacement}
```

In our example:

- `R1` — the original variable.
- `_R1.fastq.gz` — the pattern we want to replace.
- `_R2.fastq.gz` — the replacement.

This allows us to automatically identify the reverse
read file without creating a separate array.

#### 1.5.7. Extracting the dataset name

We also need a unique name for each output file.

Our R1 variable contains the complete path to the
forward read file, but we only want the dataset name.

For this purpose, we can use the `basename` command:

```bash
sample=$(basename "$R1" _R1.fastq.gz)
```

The `basename` command removes the directory path
and, if specified, a suffix from the file name.

For example:

```text
Original path:
 /path/to/data/Sample1_R1.fastq.gz

Remove directory path:
 Sample1_R1.fastq.gz

Remove suffix:
 Sample1
```

The syntax `$()` is called command substitution.

It executes a command and allows us to store its
output in a variable.

#### 1.5.8. Checking our variables

Before running any computationally demanding analysis,
it is good practice to check that our variables
contain the expected information.

```bash
echo "Dataset: $sample"
echo "Forward reads: $R1"
echo "Reverse reads: $R2"
echo "Database directory: $DB_DIR"
echo "Output directory: $OUTPUT_DIR"
echo "Number of CPUs: $SLURM_CPUS_PER_TASK"
```

These messages will also be recorded in our SLURM
log files, making troubleshooting easier.

#### 1.5.9. Constructing the Kaiju command

Now we can replace the original paths, file names
and computational parameters with variables.

```bash
kaiju \
    -t "${DB_DIR}/nodes.dmp" \
    -f "${DB_DIR}/kaiju_db_refseq_nr.fmi" \
    -i "$R1" \
    -j "$R2" \
    -o "${OUTPUT_DIR}/${sample}.kaiju.out" \
    -z "$SLURM_CPUS_PER_TASK" \
    -a greedy
```

Notice that we also replaced the number of threads
with the SLURM variable:

```bash
$SLURM_CPUS_PER_TASK
```

This ensures that Kaiju uses the number of CPUs
requested in our SLURM script.

Our script is now automated and can process multiple
datasets without manually changing the input and
output file names.

#### 1.5.10. Adding messages and timestamps to the script

When running computational jobs, we cannot always observe
what is happening during the analysis.

The `echo` command allows us to print messages that help
us monitor the progress of our script and identify
potential problems.

At the beginning of the script, after the SLURM directives,
add:

```bash
echo "Job started: $(date)"
```

At the very end of the script, add:

```bash
echo "Job finished: $(date)"
```

Here:

- `echo` prints a message to standard output.
- `date` returns the current date and time.
- `$(date)` executes the `date` command and inserts its
  output into our message.
#### 1.5.11. Checking and submitting the script

Once you have finished writing your script, save it
and exit the nano text editor:

- `Ctrl + O` — save the file.
- `Enter` — confirm the file name.
- `Ctrl + X` — exit nano.

Make sure that you are in your `Practical2/` directory:

```bash
pwd
```

Before submitting the job, check your script for
Bash syntax errors:

```bash
bash -n scripts/kaiju.sh
```

If nothing is printed, no Bash syntax errors were detected.

However, this does not guarantee that file paths,
software parameters or computational settings are correct.

How to submit the script to SLURM:

```bash
sbatch scripts/kaiju.sh
```

You should receive a message similar to:

```text
Submitted batch job 123456
```

The number represents your job ID.

The `sbatch` command submits your script to the SLURM
scheduler. The job will start when the requested
computational resources become available.

#### 1.5.12. Monitoring your job

To check the status of your submitted jobs, use:
#### Understanding job states in SLURM

When monitoring your jobs using:

```bash
squeue -u "$USER"
```

the `ST` column indicates the current state (status)
of your computational job.

| ST | State | Explanation |
|---|---|---|
| PD | Pending | The job is waiting for computational resources or scheduling. |
| R | Running | The job is currently being executed. |
| CG | Completing | The job has finished execution and SLURM is performing cleanup. |
| CD | Completed | The job has finished successfully. |
| F | Failed | The job terminated unsuccessfully. |
| CA | Cancelled | The job was cancelled by the user or administrator. |
| TO | Timeout | The job exceeded its requested execution time. |
| OOM | Out of memory | The job exceeded its allocated RAM. |
| S | Suspended | Job execution has been temporarily suspended. |
| NF | Node failure | The job terminated because of a computational node failure. |
| CF | Configuring | Resources have been allocated and are being prepared for execution. |

For pending jobs (PD), the `NODELIST(REASON)` column
provides information about why the job has not started.

Common reasons include:

| Reason | Explanation |
|---|---|
| Resources | The requested computational resources are currently unavailable. |
| Priority | Other jobs have higher scheduling priority. |
| JobArrayTaskLimit | The maximum number of simultaneously running array tasks has been reached. |
| Dependency | The job is waiting for another job to finish. |
| QOSMaxCpuPerUserLimit | The user has reached the CPU limit defined by the scheduling policy. |
| ReqNodeNotAvail | The required computational node is unavailable. |

**Important:** Once a job has finished or failed, it
normally disappears from `squeue`. This does not
necessarily mean that it completed successfully.

To check the final status of a job, use:

```bash
sacct -j JOB_ID
```

To obtain more detailed information about resource usage:

```bash
sacct -j JOB_ID \
    --format=JobID,State,Elapsed,AllocCPUS,ReqMem,MaxRSS,ExitCode
```

Replace `JOB_ID` with your actual job identifier.

#### 1.5.13. Exploring the log files

Check whether the log files have been created:

```bash
ls -lh logs/
```

For example, if your job ID is 123456, you can inspect
the standard output of the first array task:

```bash
cat logs/kaiju_123456_1.out
```

To inspect the standard error file:

```bash
cat logs/kaiju_123456_1.err
```

To monitor a log file while the job is running:

```bash
tail -f logs/kaiju_123456_1.out
```

Press `Ctrl + C` to stop monitoring the file.
This will not cancel your computational job.

#### 1.5.14. Checking computational resource usage

After the job has finished, use:

```bash
sacct -j JOB_ID --format=JobID,State,Elapsed,AllocCPUS,ReqMem,MaxRSS,ExitCode
```

| Parameter | Description |
|---|---|
| JobID | Job identifier |
| State | Final job status |
| Elapsed | Actual execution time |
| AllocCPUS | Number of allocated CPUs |
| ReqMem | Requested RAM |
| MaxRSS | Maximum resident memory usage recorded for a task |
| ExitCode | Exit status of the job |

#### 1.6 Final script to submit

Create new script 

```bash
nano scripts/kaiju.sh
```
Create folder for kaiju logs and kaiju results

```bash
mkdir -p logs/kaiju results/kaiju
```

Copy script

```bash
#!/bin/bash -l
#SBATCH -A hpc2ncourses2026-021
#SBATCH --job-name=kaiju
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=220G
#SBATCH --time=03:00:00
#SBATCH --array=1-2%1
#SBATCH --output=logs/kaiju/%x_%A_%a.out
#SBATCH --error=logs/kaiju/%x_%A_%a.err

module --force purge
module load GCC/13.3.0 Kaiju

# Define directories
DATA_DIR="/proj/nobackup/bioinf2026/metagenomics/Practical_2/data"
DB_DIR="/proj/nobackup/bioinf2026/metagenomics/Practical_2/kaiju_db"
OUTPUT_DIR="results/kaiju/"

# Create an array of forward read files
R1_FILES=("${DATA_DIR}"/*_R1.fastq.gz)

# Select the input files
R1="${R1_FILES[$SLURM_ARRAY_TASK_ID-1]}"
R2="${R1/_R1.fastq.gz/_R2.fastq.gz}"

# Extract the dataset name
sample=$(basename "$R1" _R1.fastq.gz)


echo "Dataset: $sample"
echo "Forward reads: $R1"
echo "Reverse reads: $R2"
echo "Database directory: $DB_DIR"
echo "Output directory: $OUTPUT_DIR"
echo "Number of CPUs: $SLURM_CPUS_PER_TASK"
echo "Job started: $(date)"


kaiju \
    -t "${DB_DIR}/nodes.dmp" \
    -f "${DB_DIR}/kaiju_db_refseq_nr.fmi" \
    -i "$R1" \
    -j "$R2" \
    -o "${OUTPUT_DIR}/${sample}.kaiju.out" \
    -z "$SLURM_CPUS_PER_TASK" \
    -a greedy

echo "Job finished: $(date)"
```

Submit the scipt

```bash
sbatch scripts/kaiju.sh
```
#### 1.7

##### *Q1. Run the following command to check the status of your computational jobs:*

```bash
squeue -u "$USER"
```
Describe and interpret the output. How many jobs or array tasks do you currently have in the queue?

For each job, report the following information:
- JOBID — job identifier.
- PARTITION — the computational partition (group of computing nodes) assigned to the job.
- NAME — job name.
- ST — current job state.
- TIME — elapsed execution time.
- NODES — number of computational nodes requested or allocated.
- NODELIST(REASON) — the allocated computational node(s) or the reason why the job is pending.
Explain what the job state abbreviations mean and, if your jobs are pending, why they have not started yet.

Include the command output in your answer.

##### *Q2 Q2. Exploring SLURM log files*

Navigate to the logs/kaiju/ directory and examine the standard output (.out) and standard error (.err) files generated during your Kaiju analysis.

Describe what information is provided in each file. Can you identify the input datasets, computational parameters, and starting and finishing times? Are there any warnings or error messages? If so, explain what they mean and whether they affected your analysis.

Include relevant parts of the log files in your answer.

##### *Q3. Evaluating computational resource usage*

After your jobs have finished, run the following command using your job ID:

```bash
sacct -j JOB_ID --format=JobID,State,Elapsed,AllocCPUS,ReqMem,MaxRSS,ExitCode
```

Describe and interpret the output. Did both jobs complete successfully? How long did each analysis take? How many CPUs were allocated, how much RAM was requested, and what was the maximum recorded memory usage?

The `sacct` command provides detailed information about completed and running SLURM jobs, including their execution status and computational resource usage.

```bash
sacct -j JOB_ID --format=JobID,State,Elapsed,AllocCPUS,ReqMem,MaxRSS,ExitCode
```

Replace `JOB_ID` with the identifier of your submitted job.

| Column | Description |
|---|---|
| `JobID` | Unique identifier of the job, array task or job step. |
| `State` | Current or final state of the job (e.g. COMPLETED, FAILED, OUT_OF_MEMORY, CANCELLED). |
| `Elapsed` | Actual execution time of the job, excluding time spent waiting in the queue. |
| `AllocCPUS` | Number of CPUs allocated to the job. |
| `ReqMem` | Amount of RAM requested when submitting the job. |
| `MaxRSS` | Maximum resident memory usage recorded for an individual task within a job step. |
| `ExitCode` | Exit status of the job, displayed as `exit_status:signal`. A value of `0:0` indicates successful termination. |

Include the command output in your answer.

#### Explore the resulted file for Sample 1
Is there anything that you can make sense of or no? MOst probably not much, but this what is there

Column	Example	Description
Classification status	C	Indicates whether the read pair was classified (C) or unclassified (U).
Read identifier	LH00409:267:22L2VYLT4:5:2149:27462:18790	Unique sequencing read identifier obtained from the FASTQ header.
Taxonomic ID	1868793	NCBI Taxonomy identifier (TaxID) assigned by Kaiju. A value of 0 indicates an unclassified read pair.

So to get the taxonomy we still need to process data further and for this kaiju has another tool, here is the script, that will combine all
outputfile in folder.

Create new script

```bash
nano scripts/kaiju_summary.sh
```
Write in script
```bash
#!/bin/bash -l
#SBATCH -A hpc2ncourses2026-021
#SBATCH --job-name=kaiju2table
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=logs/kaiju/%x_%j.out
#SBATCH --error=logs/kaiju/%x_%j.err

set -e

module --force purge
module load GCC/13.3.0 Kaiju

# Define directories
DB_DIR="/proj/nobackup/bioinf2026/metagenomics/Practical_2/kaiju_db"
INPUT_DIR="results/kaiju"
OUTPUT_DIR="results/kaiju/summary"

# Create output directory
mkdir -p "$OUTPUT_DIR"

echo "Input directory: $INPUT_DIR"
echo "Database directory: $DB_DIR"
echo "Output directory: $OUTPUT_DIR"
echo "Taxonomic rank: phylum"
echo "Job started: $(date)"

kaiju2table \
    -t "${DB_DIR}/nodes.dmp" \
    -n "${DB_DIR}/names.dmp" \
    -r phylum \ 
    -o "${OUTPUT_DIR}/phylum_summary.tsv" \
    "${INPUT_DIR}"/*.kaiju.out

echo "Job finished: $(date)"
```
##### *Q4. Understanding the kaiju2table command*

Consult the documentation for kaiju2table, either by accessing its help message in the terminal or by visiting the official Kaiju GitHub repository.

Explain the purpose of kaiju2table and describe what each parameter in the provided command means.

Is it possible to generate taxonomic abundance tables at different taxonomic ranks? If so, list the available ranks and explain how you would modify the command to generate a genus-level summary instead of a phylum-level summary.

Include the modified command in your answer.

##### *Q5. Comparing taxonomic profiles between samples*

Examine the phylum-level taxonomic summary generated by kaiju2table. Select one bacterial phylum (other then "Bacteroidota") present in both samples and compare its relative abundance (%) and the number of read pairs assigned to it.

Are there any differences between the two samples? Describe your observations and suggest possible explanations for these differences.

Hint: Use the grep command to extract lines containing a specific taxonomic name from the summary table.

```bash
grep "Bacteroidota" results/summary/phylum_summary.tsv
```
**YOU ARE DONE!!! CONGRATS!!!**
