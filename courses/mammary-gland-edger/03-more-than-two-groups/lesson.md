# More than two groups

**The question.** The experiment has six groups. How do you ask about three of them at once, or whether two kinds of cells react in the same way?

**Why it matters.** Many people test every pair of groups and compare the lists. That gives many lists and no answer. One test
for the real question is shorter and more reliable.

**The goal.** Draw the strongest genes in all samples, test three groups together, and test a difference of differences.

## What you will learn

- How to read a heat map with trees.
- How one test can cover several groups.
- What an interaction is.

## Data

Reads of 27,179 mouse genes in twelve samples (Fu and others, 2015; GEO GSE60450). The samples are two kinds of cells of the
mammary gland, **basal** (B) and **luminal** (L), from virgin, pregnant and lactating mice. There are two mice for each of the six groups. The lessons follow [From reads to genes to pathways](https://bioconductor.org/packages/release/workflows/html/RnaSeqGeneEdgeRQL.html),
a workflow by the authors of edgeR, and compare the numbers it prints with ours.

The names of the genes come from Bioconductor's annotation of the mouse. That file is large, 400 MB when unpacked.

## Step: What do the strongest genes do elsewhere?

Rows are the 30 most certain genes of the last lesson, and columns are all twelve samples. Each row is scaled to itself: red is high **for this gene**.

The trees join what is alike. Again the two mice of a group stay together, and the two kinds of cells are apart. R draws the same tree from the bottom up.

## Step: Does a gene change anywhere among three groups?

This is the analysis of variance for counts. Three groups give three pairs, but the third follows from the other two: if you know two differences,
you know the last. So the test counts two.

11,145 genes change somewhere among the three luminal groups. The test does not say where. The columns of changes do.

## Step: Do both cell types change in the same way?

First take the change from pregnant to lactating in the luminal cells, then the same in the basal cells, and subtract. If both change
alike, nothing is left. This is an **interaction**.

*Ppl* is the clearest case: with milk it goes down in the luminal cells and up in the basal ones. In total, 5,651 genes react differently.

## Step: Why do some digits differ from the workflow?

For the same reason as in the last lesson: the shared scatter differs in the sixth digit. The largest difference is 0.5 percent, which includes the
rounding of the printed numbers.

## Step: Are these the numbers of the workflow?

The table compares them. There is no Python program here, because edgeR exists in R only.

## Exercises

1. How many genes change anywhere among the three basal groups?
2. How many genes differ between the basal and the luminal cells, averaged over the three states?
3. Do both cell types change in the same way from virgin to pregnant? How many genes do not?

## Common mistakes

- **"Significant here, not there, so they differ."** One p-value may be 0.04 and the other 0.06. Test the difference itself.
- **Comparing colours between rows of a heat map.** Each row has its own scale.
- **Forgetting a sign in the weights.** Look at one gene's counts to check the direction.
