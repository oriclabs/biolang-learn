# What do the counts look like?

**The question.** What is in a table of counts, and are the samples comparable?

**Why it matters.** A test will always give numbers. Whether they mean anything depends on the counts. A few pictures
show in a minute what a test hides: a failed sample, swapped names, or groups that differ altogether.

**The goal.** Read the counts of an RNA-seq experiment, and look at them before testing anything.

## What you will learn

- How to read the output of featureCounts.
- Why counts are shown as logarithms.
- What library size and gene length do to a count.

## Data

Reads of baker's yeast (Lee and others, 2008), counted for 7,127 genes: three samples of the wild type and three of a
mutant that cannot break down RNA as it should. The lessons follow the chapter on differential expression of the
[RNA-seq data analysis workshop](https://genomicsaotearoa.github.io/RNA-seq-workshop/) by Genomics Aotearoa and the
University of Otago, and compare the numbers it prints with ours.

## Step: How do the counts come in?

The program featureCounts writes a row for each gene. Six columns describe the gene, and then comes a column for each
sample, named after its file. Shorter names make the rest easier: WT for the wild type, MT for the mutant.

## Step: How unequal are the counts?

Very. A few genes have hundreds of thousands of reads, and most have a few hundred, so the boxes are flat lines. About
560 genes of the wild type have no reads at all, and about 430 of the mutant.

## Step: What do logarithms change?

Now all genes are visible. A gene without reads has no logarithm, so half a read is added first.

The two groups have different shapes. The mutant has more genes in the middle and fewer with very many reads. Usually the curves
of all samples lie on top of each other. Here the mutant keeps RNA that the wild type destroys, so a large
difference is what we expect. In another experiment it would be a warning.

## Step: Were all samples read equally often?

Nearly: 4.6 to 4.9 million reads. If a sample has twice as many, all its genes seem twice as active. Every method in the
next lessons therefore takes the library size into account.

## Step: How long is the gene?

A long gene breaks into more pieces and gets more reads. **RPKM** divides the reads by the millions of reads in the
sample and by the length of the gene in thousands of letters. It compares genes within a sample.

For comparing the same gene between samples the length does not matter, so the next lessons do without it. The workshop
takes the lengths from another source, so its RPKM values differ a little from ours. Ours come with the counts.

The factors of **TMM** correct for something else: if a few genes take many reads, less is left for all others. Here
they are 0.84 for the wild type and 1.18 for the mutant.

## Step: Are these the numbers of the workshop?

The table compares them. The Python program leaves out TMM and RPKM, because the factors come from the R package edgeR.

## Exercises

1. How many genes have no read in any sample?
2. Which share of all reads of WT1 do its ten most abundant genes take?
3. How many times more reads does the best read sample have than the least read one?

## Common mistakes

- **Giving RPKM to a program that tests counts.** DESeq2 and edgeR need the whole counts.
- **Trusting column names.** Check once that each column is the sample you think it is.
- **Comparing two genes by their counts.** The longer one gets more reads for the same activity.
