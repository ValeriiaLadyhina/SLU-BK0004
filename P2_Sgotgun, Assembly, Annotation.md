# Practical 2. Shotgun metagenomics and genome annotation

## Introduction

Imagine that you have received shotgun metagenomic sequencing
data from a research project. The sequencing has been completed,
the quality of the reads has been assessed, and low-quality
and host-derived sequences have been removed.

You are now ready to investigate the microbial community.

However, unlike in Practical 1, you have not been provided
with a complete analytical pipeline. You need to decide which
tools to use, find out how to access them, understand their
requirements and develop your own analytical workflow.

This is a common situation in bioinformatics research.
Knowing how to run a particular tool is important, but knowing
how to find, evaluate and use unfamiliar tools independently
is an equally important skill.

During this practical, we will investigate three main
biological questions:

1. Which microorganisms are present in our samples?
2. Can we reconstruct genomic sequences from our sequencing reads?
3. Which genes are present, and what are their potential functions?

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

To search for Kaiju, run:

```bash
module spider Kaiju
```

The `module spider` command searches for available software
modules, including modules that may require additional
dependencies to be loaded.

Depending on the software and the computational environment,
you may encounter several different situations:

1. The required tool is available.
2. Multiple versions of the tool are available.
3. The tool is available, but only an older version is installed.
4. The tool requires additional software modules to be loaded.
5. The tool is not available on the server.

Each of these situations requires a slightly different
approach.

### 1.3. Understanding software versions and dependencies

Finding a software module does not necessarily mean that
the tool is immediately ready to use.

Bioinformatics tools often depend on other software,
libraries, compilers or programming languages.

To obtain more information about a specific software version,
you can use:

```bash
module spider Kaiju/<version>
```

Replace `<version>` with one of the versions identified
in the previous step.

Read the output carefully. It may contain information about
additional modules that must be loaded before Kaiju can
be used.

#### Questions

- Is Kaiju available on Kebnekaise?
- Which versions are available?
- Does Kaiju require any additional modules?
- Which version would you choose and why?

Remember that the newest version is not necessarily always
the most appropriate one. Compatibility, reproducibility
and known software issues should also be considered.

### 1.4. What if the software is not available?

In research, you will frequently encounter situations where
the software you need is not installed on your computational
system or where the available version does not meet your
requirements.

On a centrally managed HPC system, such as Kebnekaise,
you may be able to contact the system administrators and
request the installation of a particular tool or software
version.

However, not every software installation request can be
accommodated. You may also be working on a system where
software management is your own responsibility.

In these situations, you need to investigate how to install
or access the software yourself.

There are several common approaches:

| Approach | Description |
|---|---|
| Environment modules | Use software installed and maintained on the HPC system. |
| Conda/Mamba | Install software and its dependencies in an isolated environment. |
| Containers | Use a preconfigured software environment, for example with Apptainer. |
| Precompiled binaries | Download an executable version of the software. |
| Installation from source | Download and compile the source code yourself. |

The appropriate approach depends on the software requirements,
your permissions and the policies of the computational system.

Before attempting any installation, you should consult
the official software documentation.

### 1.5. Exploring software documentation

Most bioinformatics tools have an official website,
a user manual or a GitHub repository.

These resources contain important information about:

- The purpose of the software.
- Installation instructions.
- Software dependencies.
- Supported input formats.
- Available reference databases.
- Command-line parameters.
- Output files.
- Example commands.
- Known issues and limitations.

For Kaiju, the official GitHub repository is available here:

https://github.com/bioinformatics-centre/kaiju

Open the repository and explore its documentation.

Do not simply copy the first command you find. First,
try to understand what the software requires and how it
should be applied to your own data.

#### Task: Investigate Kaiju

Using the official documentation, answer the following
questions:

1. What is the main purpose of Kaiju?
2. What classification strategy does Kaiju use?
3. Does Kaiju support paired-end sequencing data?
4. Which input file formats does Kaiju accept?
5. Does Kaiju require a reference database?
6. Which reference databases are available?
7. How can Kaiju be installed?
8. What output files does Kaiju generate?
9. Can Kaiju use multiple CPU cores?
10. Which scientific publication should be cited when
    using Kaiju?

You do not need to memorise all the available parameters.

The aim of this exercise is to learn how to find the
information required to use an unfamiliar bioinformatics
tool independently.
