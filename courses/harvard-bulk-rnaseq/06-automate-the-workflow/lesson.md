# One program for the whole workflow

**The question.** You ran every tool by hand, and it worked. Next month 40 new samples arrive. Will you do it all again, in exactly the same way?

**Why it matters.** Typing commands for 40 samples takes days, and one wrong option in sample 23 is hard to find. A program treats all samples the same. It is also your lab notebook: it says what was done, with which version.

**The goal.** Follow the last lesson of Harvard's bulk RNA-seq course. Write one program that takes the reads of any number of samples through FastQC, STAR, Qualimap and Salmon. Then hand over a table of counts, ready for the next course.

## What you will learn

- How to write the steps for one sample once, and use them for all.
- How to run several samples at the same time.
- How to go on after a crash without starting from zero.
- How to keep one bad file from stopping the rest.

## Before you start

The tools run in containers. Install [Docker](https://docs.docker.com/get-docker/) or [Podman](https://podman.io/) and start it. Give it at least 6 GB of memory and 5 GB of disk. With less, set `at_once` to 1.

## Data

| File | What it holds |
|---|---|
| `unix_lesson.zip` | The course's files: reads of six samples, chromosome 1 and its genes. 169 MB, and 613 MB unpacked |

## Step: Unpack the reads and the genome.

Each kind of result gets its own folder. Two are new: `logs` for what the tools say, and `done` for the marks of finished steps.

## Step: Write down the settings once.

Everything you may want to change stands at the top: the genome, the genes, how many samples to run at once, and the version of each tool. The course loads its tools with `module load`, version numbers included. Here the version is part of the container's name.

Without versions you can't repeat your own analysis next year.

## Step: Run a step only when it is not done.

Every step does the same four things:

1. If its mark is there, do nothing.
2. Write the time, the tool and the command to the sample's log.
3. Run the tool, and add what it says to the log.
4. If it worked, leave a mark.

Why a mark, and not just a look at whether the result is there? A tool that was stopped halfway leaves half a file behind. It looks finished, but isn't. The mark comes last, so it is always true.

## Step: Prepare the indexes.

They are made once, for all samples. They use the same function, so they too have a log and are skipped the second time.

## Step: Write the workflow for one sample.

The function takes the path of a FASTQ file. The sample's name comes from the name of the file, and all the results are named after it. The course does the same with `$1` and `basename` in a shell script.

If a step fails, the later ones are not tried: Qualimap can't read a BAM file that STAR never wrote.

## Step: Try it on one sample.

Always do this first. A mistake in the program shows up after one minute, and not after a night.

## Step: Run it on all samples, two at a time, with a damaged file among them.

On a cluster, you would send one job for each sample, as the course does. On one computer, `par_map` runs a few side by side. More is not always faster: each STAR takes more than 1 GB of memory here, and about 30 GB for the whole human genome.

We cut one file off in the middle, as happens when a download breaks. Read the output:

- `Irrel_kd_1` was *kept*. It was done in the step before, so no time is lost.
- The other five were *made*.
- `Damaged` *failed* in FastQC, and nothing more was tried with it. The other samples didn't notice.

## Step: See why the file failed.

The log has the reason, in FastQC's own words. Without a log, all you would know is that something went wrong.

The remedy is to download the file again. The program then needs only that sample.

## Step: Collect the counts of the samples that worked.

One table, with a row for each transcript and a column for each sample. This is where the course on the reads ends. The next one starts with such a table and asks which genes changed.

Remember lesson 3: for a real analysis, add the mouse gene to the transcripts first.

## Common mistakes

- **Going on after an error.** Check the exit code of every tool. Zero means it worked.
- **Changing an option halfway.** Then half of your samples are made differently. Delete the folder `done` and run all again.
- **Running all samples at once.** The computer runs out of memory, and everything stops. Start with two.
- **Skipping the test on one sample.**

## Your own data

Change the settings and the list of files. For hundreds of samples or a cluster, look at [Nextflow](https://www.nextflow.io/) or [Snakemake](https://snakemake.github.io/), and the ready-made workflow [nf-core/rnaseq](https://nf-co.re/rnaseq). They follow the same ideas: steps, marks, logs and versions.

## Exercises

These work on a small stand-in for the tools, so they run in seconds.

1. Run a list of three steps twice, and count how many are made and how many kept.
2. A step fails. How many of the four steps have a mark afterwards?
3. Six samples take 10 minutes each. How long does it take with two at a time, and with four?
