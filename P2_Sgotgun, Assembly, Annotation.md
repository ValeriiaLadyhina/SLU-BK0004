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

## 1. Taxonomic profiling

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

#### 1.4.2. Copy the input sequencing data

The sequencing data for this practical are available
in the shared course directory.

```bash
ls /proj/nobackup/bioinf2026/metagenomics/Practical_2/data/*.fastq.gz data/
```
You should see four FASTQ files corresponding to two paired-end sequencing datasets (Sample1 and Sample2).
Each dataset consists of two files: forward reads (R1) and reverse reads (R2).

Check the total size of the input data:

```bash
du -sh /proj/nobackup/bioinf2026/metagenomics/Practical_2/data/*
```
