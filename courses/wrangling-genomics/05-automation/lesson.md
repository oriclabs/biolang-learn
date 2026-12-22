# How do mutations pile up over 50,000 generations?

**The question.** The course sampled one clone of the Ara-3 population at generation 5,000, one
at 15,000 and one at 50,000. How many variants does each carry, and why does the last one carry
so many more?

**Why it matters.** The last lesson ran the workflow on one clone, one command at a time: about
eight commands, each with long file names. Three clones would be twenty-four, fifty samples
four hundred, and every one typed by hand is a chance for a mistake. Writing the steps once and
running them on every sample is how real projects are done, and it makes the work repeatable.

**The goal.** Write the course's two scripts, one for the quality of the reads and one for
variant calling, as functions. Run them on every sample, then count each clone's variants and
compare them with its generation.

## What you will learn

- How to turn a series of commands into a function that takes a sample's name.
- How to build each sample's file names from its name, so a loop needs only the list of samples.
- How to run the same steps on every file of a folder, with a message at each stage.
- How the number of mutations grows over the experiment, and what a mutator is.

## Data

All from the earlier lessons: the six untrimmed FASTQ files of lesson 2, the course's metadata
of lesson 1, and the REL606 genome and the small trimmed reads of lesson 4.

| File | What it holds |
|---|---|
| `SRR*_1.fastq.gz`, `SRR*_2.fastq.gz` | The reads of `SRR2584863`, `SRR2584866` and `SRR2589044`, both ends, as sequenced |
| `Ecoli_metadata_composite.csv` | Each clone's strain, generation, and whether it is a mutator |
| `ecoli_rel606.fasta.gz` | The REL606 genome, the ancestor |
| `sub.tar.gz` | 175,000 trimmed read pairs of each clone |

## The course's scripts

The course writes two shell scripts. `read_qc.sh` runs FastQC on the untrimmed files, moves its
reports to `results/fastqc_untrimmed_reads`, unzips them and puts their summaries into
`docs/fastqc_summaries.txt`. `run_variant_calling.sh` indexes the genome once, then loops over
the small trimmed reads: for each first file of a pair it works out the sample's name, names
every file from it, and runs the seven commands of the last lesson.

Here each script is a function. A shell script is run as a program of its own; a function is
called from the program, with what it needs as arguments, and gives back what it made.

## Step: Write the quality control script.

`read_qc` takes the folder of FASTQ files, the folder for the reports and the folder for the
summary. It prints a message before each stage, as the course's `echo` lines do: "Running FastQC
...", "Saving FastQC results...", "Saving summary...". In BioLang, `fastq_qc()` is FastQC's
analysis and `write_fastq_qc()` writes its report folder, the same files FastQC's zip holds, so
there is nothing to unzip.

## Step: Run the quality control script.

One call runs it on all six files. The summaries file has 66 lines: 11 modules for each of the
six files, each line the verdict, the module and the file. 40 modules pass, 14 warn and 12 fail,
as in lesson 2. FastQC itself gives the same verdicts in the R and Python versions.

## Step: Get the genome and the small trimmed reads.

As in the last lesson: the genome is unpacked into `data/ref_genome` and the small reads into
`data/trimmed_fastq_small`, two files for each clone.

## Step: Find the tools.

The same pinned images as the last lesson, each pulled once. `run` runs one command in a tool's
image and stops the program if the tool fails, as `set -e` stops the course's script.
`vcfutils.pl` is copied out of the bcftools image once, to run in the Perl image.

## Step: Write the variant calling script.

`call_variants` is the body of the course's loop. It gets the first FASTQ file of a pair, prints
it, and takes the sample's name from it by removing `_1.trim.sub.fastq`, as `basename` does in
the shell. From the name come the eight file names the course gives variables to: the two FASTQ
files, the SAM file, the BAM file, the sorted BAM file, the raw BCF file, the variants and the
filtered variants. Then the seven commands run in order. The function gives back the sample's
name and its two VCF files, for the next step.

## Step: Run the variant calling script.

The genome is indexed once, outside the loop. Then the function runs for each first file of a
pair, found by name: `SRR2584863`, `SRR2584866`, then `SRR2589044`, each with the messages the
course's script prints.

## Step: Count the variants of each sample.

The course's exercise counts the lines of each filtered VCF file that are not headers: 10 for
`SRR2589044`, 25 for `SRR2584863` and 766 for `SRR2584866`, as the course's answer gives.

The metadata adds what the files cannot say: `SRR2589044` is strain REL2181A from generation
5,000, `SRR2584863` REL7179B from generation 15,000, and `SRR2584866` REL11365 from generation
50,000. Only REL11365 is marked as a mutator. Between generations 5,000 and 15,000 the count goes
from 10 to 25; by generation 50,000 it is 766, 675 of them SNPs. A mutator has lost part of its
DNA repair, so it copies its genome with many more errors and gathers mutations far faster: the
last lesson found its variant in *mutL*, a gene of mismatch repair.

## Step: Save the results.

FastQC's verdicts on each module of each file, and the variant counts of each clone with its
generation.

## Common mistakes

- **A loop that names its files by hand.** Build every file name from the sample's name, as the
  function does, so a new sample needs no new code.
- **Indexing the genome inside the loop.** It is the same for every sample: index it once.
- **Carrying on after a failed step.** Without `set -e`, or a check like `run`'s, a failed
  alignment leaves an empty file and every later step runs on it.
- **Reading too much into a count.** 766 against 10 is a real difference here, but the counts
  come from a small subset of the reads; the course's bonus exercise runs the full files.

## Your own data

1. Put each step in a function that takes a sample's name and builds its file names.
2. Make the list of samples from the files themselves, or from a sample sheet.
3. Stop at the first failure, and print where each sample is.
4. Join the results to the samples' metadata, so the counts can be compared with what is known
   about each sample.

## Exercises

1. Which of the three clones is a mutator, by the course's metadata, and from which generation?
2. Which FastQC module fails in the most of the six untrimmed files?
3. How many variants does each clone keep after filtering, from the earliest generation to the
   latest?

## Results

The two functions give the course's numbers: 66 summary lines, 40 modules passing, 14 warning
and 12 failing, and 10, 25 and 766 filtered variants for generations 5,000, 15,000 and 50,000.
The same scripts in R and Python, with FastQC itself, give the same verdicts and the same counts.
