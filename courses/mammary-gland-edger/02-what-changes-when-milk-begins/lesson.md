# What changes when milk begins?

**The question.** Which genes change in the basal cells when a pregnant mouse starts to give milk?

**Why it matters.** Two mice against two is a small experiment. A method that is too sure of itself would report hundreds of
genes that merely differ between two mice. edgeR's quasi-likelihood test was made to avoid this.

**The goal.** Estimate how much mice of the same group differ, test each gene, and ask for changes that are large enough to matter.

## What you will learn

- What the biological coefficient of variation says.
- How genes lend each other certainty.
- How to test for a change *larger than* a limit.

## Data

Reads of 27,179 mouse genes in twelve samples (Fu and others, 2015; GEO GSE60450). The samples are two kinds of cells of the
mammary gland, **basal** (B) and **luminal** (L), from virgin, pregnant and lactating mice. There are two mice for each of the six groups. The lessons follow [From reads to genes to pathways](https://bioconductor.org/packages/release/workflows/html/RnaSeqGeneEdgeRQL.html),
a workflow by the authors of edgeR, and compare the numbers it prints with ours.

The names of the genes come from Bioconductor's annotation of the mouse. That file is large, 400 MB when unpacked.

## Step: How much do two mice of a group differ?

Even the same gene in two equal mice never gives the same count. The **biological coefficient of variation** is that difference in percent,
beyond what counting itself brings. Here it is 11.6 percent. These are laboratory mice, closely related. Humans differ far more.

Each point is a gene. The blue curve is the trend, and the red line the value for all together.

## Step: How sure are we of each gene's scatter?

Two mice say little about a single gene (black). So its value is drawn towards the trend of all genes (red). The other genes count for as much as 6.3
more degrees of freedom.

## Step: Which genes change?

5,363 genes, a third of all. A positive change means more in lactation. *Csn1s2b*, one of the first, is a protein of milk.

The groups are given as weights: 1 for lactating and -1 for pregnant basal cells, 0 for the rest.

## Step: Which genes change by more than half?

A third of all genes is too many to look at. It is tempting to keep only those above a limit, but an uncertain gene passes such a limit by luck.

It is better to put the limit into the test: is the change **certainly** larger than 1.5-fold? That leaves 1,099 genes. Exercise 3 shows how many a
plain cut would keep.

## Step: Why do some digits differ from the workflow?

The scatter that all genes share is found by a search, and the two programs end it at slightly different points: 0.013470 and
0.013474. Because of this, p-values differ by up to 0.4 percent. One gene more passes the limit of 0.05: 2,566 are higher in lactation, not 2,565.

## Step: Are these the numbers of the workflow?

The table compares them. There is no Python program here, because edgeR exists in R only.

The workflow was printed with edgeR 5.0, and so is our R program. Older versions find 714 and 404 genes in the test with a limit, not 702
and 397, because its formula was changed.

## Exercises

1. How many genes change at all when milk begins in the luminal cells?
2. And how many by more than a doubling or halving?
3. How many of the genes found in the basal cells would a plain cut at 1.5-fold keep, without the stricter test?

## Common mistakes

- **Reading a small p-value as a large change.** *Wif1* is among the first and changes less than fourfold.
- **Cutting twice.** A limit for the p-value and one for the change do not add up to a fair test.
- **Counting cells or lanes as mice.** Only separate animals tell you how much animals differ.
