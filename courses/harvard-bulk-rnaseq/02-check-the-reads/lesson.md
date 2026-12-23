# Check your reads, and find a gene that isn't human

**The question.** Six files of reads arrive. The quality report shows red marks for three of them. Is the sequencing bad, or is this what the experiment should look like?

**Why it matters.** FastQC judges every file as if it held random pieces of a genome. RNA is not that. If you trust the marks blindly, you throw away good samples. If you ignore them,
you miss real trouble.

**The goal.** Follow the FastQC lessons of Harvard's bulk RNA-seq course on its own reads: run FastQC on six samples, read the marks one by one, and find out where the repeated
sequences come from.

## What you will learn

- What a read and its quality scores are.
- Which FastQC warnings are normal for RNA-seq.
- How to trace a repeated sequence back to its gene.

## Before you start

FastQC runs in a container. Install [Docker](https://docs.docker.com/get-docker/) or [Podman](https://podman.io/) and start it. The lesson fetches the rest.

## Data

| File | What it holds |
|---|---|
| `unix_lesson.zip` | The course's files: reads of six samples, chromosome 1 and its genes. 169 MB, and 613 MB unpacked |
| `mouse_mov10.fa` | The mouse messenger RNA of Mov10, NM_008619.3, from NCBI |

The cells are human (HEK293F). In three samples, `Mov10_oe`, they were given an extra MOV10 gene. The other three, `Irrel_kd`, are controls. The files hold only the reads that belong to
chromosome 1, 147,000 to 306,000 for each sample. The full samples have about 40 million.

## Step: Unpack the reads.

`unzip` puts the course's files into `data/unix_lesson`.

## Step: Look at one read.

A read has a name, its bases, and a quality symbol for each base. The symbol stands for a number: 20 means one error in 100, 30 one in 1,000. This read starts with `N`, a base the
machine couldn't tell, with the lowest score, 2.

## Step: Run FastQC on every sample.

FastQC writes a report for each file: a page to look at, `fastqc_data.txt` with every number, and `summary.txt` with its marks. We read the numbers, so we can compare the
samples.

All reads are 100 bases long. Two things already differ: the Mov10 samples have more GC, 47% against 44%, and more duplicates.

## Step: Put the verdicts side by side.

One row for each check, one column for each sample. Where all six agree, the cause is the method. Where the groups differ, look closer:

- **Per base sequence content** fails everywhere.
- **Per base sequence quality** fails for two Mov10 samples.
- **Per sequence GC content** fails for all three Mov10 samples and no control.

## Step: Follow the quality along the read.

![Mean quality along the read for six samples](figures/quality.svg)

The quality falls towards the end. That is normal: with every base, more copies in a spot fall out of step, and the light gets weaker. In the Mov10 samples it falls faster. In two of them, a quarter of the
reads score only 2 near position 96.

You don't need to trim for this. Salmon and STAR, the tools of the next lessons, can skip bad ends. A sudden drop in the middle would be different: then ask the people who ran the machine.

## Step: See the first bases, which are never random.

![Share of each base along the read](figures/bases.svg)

In the first 12 positions the bases jump up and down, by up to 41 points. After that, they stay within 6. The short primers that start the copying prefer some sequences. Every RNA-seq sample made this way looks
like that, so this check nearly always fails.

## Step: Compare the GC of the reads.

![GC content of the reads for six samples](figures/gc.svg)

The controls have one hill, highest at 42%. The Mov10 samples have a second, sharp peak at 56%. A sharp peak means many reads from one source: a contamination, or one very active gene.

## Step: Ask where the repeated sequences come from.

FastQC lists every sequence that makes up more than 0.1% of the reads. The course says they belong to MOV10, the gene added to the cells. Let's check: join the exons of human MOV10 and search.

Only 2 of 35 are found in the first Mov10 sample. Search the mouse gene instead, and 34 of 35 are there, letter for letter. In the third sample it is 30 of 34, and none in human MOV10. **The added gene is mouse Mov10.** The two genes are so alike that
an aligner still places the reads on the human one, but in these stretches they differ at about one letter in twenty.

So the red marks have a good reason. The sharp GC peak and the duplicates are the added gene. The experiment worked.

The one sequence left over in the first sample is from CSDE1, an active gene of the cells themselves. The controls have it on their lists too.

## Common mistakes

- **Throwing out a sample because of a red mark.** Ask first whether the mark is normal for RNA.
- **Looking at one report at a time.** Side by side, you see at once whether a mark belongs to the method or to the sample.
- **Removing duplicates from RNA-seq.** An active gene gives the same piece many times. Those are real.
- **Taking the name of a gene for the gene.** "MOV10" was mouse. This matters in the next lesson.

## Your own data

Change `samples` and `reads_of` to your files. If a sequence is repeated and you don't know it, paste it into [BLAST](https://blast.ncbi.nlm.nih.gov/), which searches all known sequences.

The marks here come from a small part of each sample. Your full files will show fewer duplicates.

## Exercises

1. Which checks give the same mark for all six samples?
2. How many bases of the first read of `Mov10_oe_1` score below 20?
3. How many letters of the first 1,000 differ if you compare human and mouse Mov10 without lining them up? Why is that number useless?
