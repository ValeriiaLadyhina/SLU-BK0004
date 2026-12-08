## Principles of Bash scripting

When working with bioinformatics data, we often need to perform
the same analysis on multiple samples. Bash scripting allows us
to automate these tasks, reduce manual work and minimise human
errors.

Below are some important Bash scripting principles that will
help you understand and develop your own bioinformatics scripts.

### 1. Overview of Bash syntax

| Syntax | Example | Purpose |
|---|---|---|
| `()` | `(a b c)` | Create an array. |
| `${}` | `${variable}` | Access the value of a variable and explicitly define its name. |
| `$(( ))` | `$((5+2))` | Perform an arithmetic calculation. |
| `[]` | `${array[0]}` | Access a specific element of an array. |
| `$()` | `$(command)` | Capture the output of a command. |
| `""` | `"$variable"` | Preserve the value of a variable as a single argument while allowing variable expansion. |
| `''` | `'$variable'` | Preserve text literally, without variable expansion. |
| `*` | `*_R1.fastq.gz` | Match filenames containing a specified pattern. |
| `\` | `command \` | Continue a command on the next line. |
| `#` | `# Comment` | Add a comment to the script. |

### 2. Creating arrays: `()`

An array allows us to store multiple values in a single variable.

```bash
samples=(Sample1 Sample2)
```

In bioinformatics, we can use arrays to store paths to multiple
sequencing files.

```bash
R1_FILES=("${DATA_DIR}"/*_R1.fastq.gz)
```

Here, we create an array containing all files in `DATA_DIR`
whose names end with `_R1.fastq.gz`.

For example, the array may contain:

```text
Sample1_R1.fastq.gz
Sample2_R1.fastq.gz
```

### 3. Working with variables: `${}`

Variables allow us to store information, such as directory
paths, filenames, sample names and computational parameters.

```bash
OUTPUT_DIR="results"
sample="Sample1"
```

We can combine variables with additional text to generate
output filenames automatically.

```bash
output1="${OUTPUT_DIR}/${sample}_R1_trimmed.fq.gz"
```

The resulting value will be:

```text
results/Sample1_R1_trimmed.fq.gz
```

Curly brackets `{}` explicitly indicate where the variable
name begins and ends.

For example, both of the following expressions are valid:

```bash
echo "$sample"
echo "${sample}"
```

However, when adding text immediately after a variable,
curly brackets may be necessary.

```diff
- output1="$OUTPUT_DIR/$sample_R1_trimmed.fq.gz"
+ output1="${OUTPUT_DIR}/${sample}_R1_trimmed.fq.gz"
```

In the incorrect example, Bash attempts to access a variable
called `sample_R1_trimmed` instead of `sample`.

If this variable has not been defined, it normally expands
to an empty string, producing an incorrect filename.

### 4. Arithmetic calculations: `$(( ))` - this one is not used in our scripts

Bash allows us to perform integer arithmetic calculations.

```bash
result=$((5+2))
echo "$result"
```

Expected output:

```text
7
```

### 5. Accessing array elements: `[]`

Individual elements of an array can be accessed using
their numerical index.

```bash
samples=(Sample1 Sample2 Sample3)

echo "${samples[0]}"
echo "${samples[1]}"
echo "${samples[2]}"
```

Expected output:

```text
Sample1
Sample2
Sample3
```
We perform the calculation directly
inside the array index:

```bash
R1="${R1_FILES[$SLURM_ARRAY_TASK_ID-1]}"
```

**Important:** `%a` cannot be used instead of
`SLURM_ARRAY_TASK_ID` in a Bash calculation.

`%a` is a SLURM filename substitution pattern used, for
example, when defining log filenames:

```bash
#SBATCH --output=logs/%x_%A_%a.out
```

| SLURM pattern | Meaning |
|---|---|
| `%x` | Job name |
| `%A` | Job array ID |
| `%a` | Job array task ID |
| `%j` | Job ID |

These patterns are interpreted by SLURM in supported
filename options, not by Bash.

### 6. Capturing command output: `$()`

Command substitution allows us to execute a command.

For example:

```bash
echo "$(date)"
```

In our scripts, we use the `basename` command to extract
the sample name from a file path.

The general syntax of `basename` is:

```bash
basename PATH_TO_FILE [SUFFIX]
```

For example:

```bash
R1="/path/to/data/Sample1_R1.fastq.gz"

sample=$(basename "$R1" _R1.fastq.gz)

echo "$sample"
```

Expected output:

```text
Sample1
```

The `basename` command removes the directory path and,
when specified, the matching filename suffix.

This allows us to generate sample-specific output
directories and filenames automatically.

### 7. Replacing parts of a variable

Bash parameter expansion also allows us to replace
parts of a string.

The general syntax is:

```bash
${variable/pattern/replacement}
```

In our scripts, we use this approach to identify
the corresponding reverse-read file.

```bash
R1="/path/to/data/Sample1_R1.fastq.gz"

R2="${R1/_R1.fastq.gz/_R2.fastq.gz}"
```

Expected result:

```text
R1: /path/to/data/Sample1_R1.fastq.gz
R2: /path/to/data/Sample1_R2.fastq.gz
```

Here, Bash searches for the first occurrence of
`_R1.fastq.gz` and replaces it with `_R2.fastq.gz`.

The original variable `R1` remains unchanged.

**Important:** This operation generates a filename but
does not check whether the corresponding file exists.

### 8. Using quotation marks


Double quotation marks allow Bash to expand variables
while preserving spaces and other characters within
their values.

```bash
sample="Sample 1"

echo "$sample"
echo "${sample}"
```

Both commands return:

```text
Sample 1
```

However, without quotation marks, Bash may interpret
the value of the variable as two separate arguments. This is why it is better to avoid spaces when you are programming, instead you can use "_".

Single quotation marks prevent variable expansion.

```bash
echo '$sample'
```

Expected output:

```text
$sample
```

It is good practice to use double quotation marks around
variables containing filenames or directory paths.

```diff
- megahit -1 $R1 -2 $R2
+ megahit -1 "$R1" -2 "$R2"
```

Without quotation marks, paths containing spaces may
be interpreted as multiple separate arguments.

### 9. Writing multiline commands

Bioinformatics tools often require multiple parameters.

To make our scripts easier to read, we can split a long
command across several lines using a backslash `\`.

```bash
megahit \
    -1 "$R1" \
    -2 "$R2" \
    -o "${OUTPUT_DIR}/${sample}" \
    -t "$SLURM_CPUS_PER_TASK"
```

Bash interprets these lines as one continuous command.

The backslash must be the final character on the line.
Do not add spaces or comments after it.

The final line of the command does not require a backslash.
