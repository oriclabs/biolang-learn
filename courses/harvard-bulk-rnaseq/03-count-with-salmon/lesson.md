# Count reads with Salmon, and find the ones that go missing

**The question.** Which transcript did each read come from? Salmon answers that in seconds. But in three of our samples, more than a third of the reads find no home. Why?

**Why it matters.** Every later step, from the plots to the list of changed genes, starts from these counts. Salmon can only count what is in its reference. A gene that isn't there is lost, or its reads
are given to a relative.

**The goal.** Follow the Salmon lessons of Harvard's bulk RNA-seq course: build an index, count six samples, read the output. Then add the gene that was put into the cells, and count again.

## What you will learn

- How Salmon finds the transcript of a read without aligning every base.
- What TPM means, and how to work it out by hand.
- When and how to add a gene to the reference.

## Before you start

Salmon runs in a container. Install [Docker](https://docs.docker.com/get-docker/) or [Podman](https://podman.io/) and start it. The lesson fetches the rest.

## Data

| File | What it holds |
|---|---|
| `unix_lesson.zip` | The course's files: reads of six samples, chromosome 1 and its genes. 169 MB, and 613 MB unpacked |
| `mouse_mov10.fa` | The mouse messenger RNA of Mov10, NM_008619.3, from NCBI |

These are the files of the [last lesson](../02-check-the-reads/), where we found that the gene added to the `Mov10_oe` cells is the mouse one.

## Step: Unpack the reads and the genome.

The reference is human chromosome 1, 249 million bases. The six files hold only reads that belong there.

## Step: Cut the transcripts out of the genome.

Salmon needs transcripts, not a genome. The course downloads those of all human genes. We make our own from chromosome 1, so you can see what a transcript is: its exons, joined in order. A gene on the
minus strand is read the other way, so its sequence is turned around.

That gives 3,854 transcripts of 2,330 genes. Most genes with several transcripts just join their exons in different ways.

## Step: Build the index.

The index lists every piece of 31 bases found in the transcripts, and where it occurs. Salmon looks up pieces of a read in this list, which is much faster than comparing whole reads. For reads
shorter than 75 bases, use a smaller number than 31. It must be odd.

## Step: Count the reads of every sample.

| Option | What it does |
|---|---|
| `-l A` | Works out by itself how the library was made. Here: `SR`, single reads from the reverse strand |
| `-r` | The file of reads. With pairs, use `-1` and `-2` |
| `--validateMappings` | Checks each match base by base, and drops the poor ones |
| `--useVBOpt` | The method for sharing out reads that fit several transcripts |

**We leave out one option of the course, `--seqBias`.** It corrects for the uneven first bases you saw in the last lesson, so it is a good idea for your own data. But it uses random samples of the reads, and then two runs
of the same file differ a little. Without it, your numbers will be the same as ours.

About 74% of the reads of the controls find a transcript, and only 63% in the Mov10 samples.

## Step: Read what Salmon writes.

Each sample gets a file `quant.sf`, with one row for each transcript:

- **NumReads** is how many reads belong to it. A read that fits two transcripts is shared, so this can be a fraction.
- **EffectiveLength** is how many places a read could start from. That is a little less than the length.
- **TPM** is transcripts per million. A long transcript gives more reads than a short one, even if there are equally many of both. So divide the reads by the effective length, then scale until a sample adds up to a million.

Worked out by hand, the first transcript gets 150,333 TPM. That is what Salmon says too.

## Step: Add the gene that was put into the cells.

The course asks: you gave your mice a gene for GFP, a protein that isn't in the mouse genome. How do you count it? Answer: add its sequence to the reference. We have just that case. The cells are human, the added gene is
mouse Mov10.

![Percent of reads that found a transcript, with and without the mouse gene](figures/mapped.svg)

With one more sequence, the Mov10 samples rise from 63% to 78%. The controls stay where they were. That is how you know it was the right sequence.

## Step: See where the added gene's reads had gone.

Before, the first Mov10 sample had 30,973 reads for MOV10. Now it has 77,125 for the mouse gene and 2,385 for the human one. So the first count was wrong twice:

- More than half of the added gene's reads were lost, because they differ too much from the human gene.
- The rest were counted as human MOV10, which had hardly changed.

The controls have no mouse gene, yet 287 to 399 reads are given to it. In places the two genes are identical, and there nobody can tell whose read it is.

## Step: Add the transcripts up to genes.

The next steps of an analysis compare genes. The course does this later with the R package tximport. In its simplest form it is a sum over the transcripts of a gene.

There are 2,320 genes, not 2,331. Forty-four transcripts are exact copies of another one, and Salmon keeps one of each. Eleven genes had only such copies. Of the rest, 1,002 have reads.

## Common mistakes

- **Forgetting an added gene.** GFP, Cre, a tag or a gene from another species: put it in the reference.
- **Comparing samples by NumReads.** A sample with more reads has more of everything. Compare with TPM, or let DESeq2 correct for it.
- **Giving TPM to DESeq2.** It needs the reads. TPM is for looking.
- **Expecting new genes.** Salmon knows only the transcripts you give it.

## Your own data

Download the transcripts of your species from [Ensembl](https://www.ensembl.org/info/data/ftp/index.html), the file ending in `cdna.all.fa.gz`. Skip the step that cuts them out. An index of all human
transcripts takes several minutes. Add `--seqBias` to the options.

The course runs Salmon on a cluster, one sample after another. The loop over `samples` here does the same.

## Exercises

1. Which gene has the most transcripts, and how many?
2. How many times more Mov10, human and mouse together, does the first Mov10 sample have than the first control? Correct for the number of reads.
3. How many bases do human MOV10 and mouse Mov10 share, as a percent, if you line them up? Compare that with the last lesson's exercise 3.
