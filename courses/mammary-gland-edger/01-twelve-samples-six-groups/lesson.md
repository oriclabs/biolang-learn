# Twelve samples, six groups

**The question.** Can the counts of a published experiment be trusted, and are they ready for a test?

**Why it matters.** With only two mice in each group, one bad sample would spoil everything. And some samples are special for a
good reason: cells that make milk do little else. A careful look tells the two apart.

**The goal.** Take the counts from the public archive, name the genes, leave out those with too few reads, and compare the samples.

## What you will learn

- How to leave out genes without looking at the groups.
- Why the total number of reads can mislead.
- How to read a map of the samples.

## Data

Reads of 27,179 mouse genes in twelve samples (Fu and others, 2015; GEO GSE60450). The samples are two kinds of cells of the
mammary gland, **basal** (B) and **luminal** (L), from virgin, pregnant and lactating mice. There are two mice for each of the six groups. The lessons follow [From reads to genes to pathways](https://bioconductor.org/packages/release/workflows/html/RnaSeqGeneEdgeRQL.html),
a workflow by the authors of edgeR, and compare the numbers it prints with ours.

The names of the genes come from Bioconductor's annotation of the mouse. That file is large, 400 MB when unpacked.

## Step: What was measured?

One row for each gene, with its number in the Entrez database, its length and twelve counts. The order of the samples is
part of the experiment's description, not of the file, so we write down the groups ourselves.

## Step: What are the genes called?

Numbers are safe but hard to read. 25,849 of them have an official symbol in this annotation. The others are left out.

The workflow counts 25,848, because its annotation is a year younger. After the next step no difference is left.

## Step: Which genes have enough reads?

A gene with two or three reads in all can never show a difference. The filter asks for about 10 reads in at least two samples, since
two is the size of the smallest group. 15,665 genes pass.

It does not ask in *which* samples the reads are. If it did, the later test would no longer be fair.

## Step: Do a few genes take most of the reads?

In the lactating luminal cells ten genes take more than half of all reads: these cells make milk. That leaves fewer reads for every
other gene, and they would all seem to go down.

The **TMM factors** correct for this. They are about 0.53 for these two samples and between 0.9 and 1.4 for the others.

## Step: Which samples are alike?

Each point is a sample. The distance between two points is the typical change of the 500 genes that differ most between them.

The two mice of a group lie next to each other. Left and right are the two kinds of cells, and downwards come virgin, pregnant and lactating.
That is what one hopes to see.

## Step: Does one sample look odd?

Each sample is compared with the average of the others. Most genes should lie around zero. The slanted lines at the left are genes with 0, 1, 2 …
reads.

In the milk sample, MCL1.LE, some genes at the upper right are both very active and far above the others. Those are the genes that take the reads.

## Step: Are these the numbers of the workflow?

The table compares them. There is no Python program here, because edgeR exists in R only.

## Exercises

1. A simpler filter keeps genes with more than 50 reads in all samples together. How many does it keep?
2. Which gene has the most reads in the lactating luminal sample MCL1.LE?
3. What do the twelve TMM factors give when they are multiplied?

## Common mistakes

- **Filtering by group.** Keeping genes "with reads in the treated samples" favours the result you hope for.
- **Dividing by the total only.** Where a few genes take half of the reads, all others look too low.
- **Removing a sample because it is far away.** Here the farthest ones are the most interesting.
