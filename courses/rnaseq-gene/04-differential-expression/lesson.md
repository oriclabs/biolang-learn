# Which genes does dexamethasone change?

**The question.** The samples split by treatment, as the last lesson showed. Which genes make
that split: which rise and which fall when airway smooth muscle cells are treated with
dexamethasone, and how sure can we be about each?

**Why it matters.** A gene list is what most RNA-seq studies report and what every later step
builds on. Thousands of genes are tested at once, so some will look changed by chance alone;
the list is only useful if it says how many of them could be false.

**The goal.** DESeq2's model fitted to every gene, a table of changes and p-values for
treated against untreated, the same test made stricter two ways and turned to two cell lines,
and the genes that change most.

## What you will learn

- Fit DESeq2's model in one step and read its results table.
- Choose the comparison: a coefficient, or two levels of a factor.
- Make the list stricter by the false discovery rate or by the size of the change.
- See why p-values are adjusted, and what an adjusted p-value means.

## Data

The airway experiment summarized to genes, `gse` from the airway data package, made into the
DESeqDataSet of the earlier lessons: whole counts, Salmon's transcript lengths, the design
`~ cell + dex` with untreated as the reference, and the 16,637 genes with 10 reads or more in
at least four samples.

## Step: Run the differential expression pipeline.

DESeq2 does three things in one call. It works out the size factors that make the samples'
counts comparable; with counts from tximeta these include each gene's transcript lengths in
each sample. It estimates each gene's dispersion, how much its counts vary beyond what
sampling alone gives, and pulls the estimates towards a trend across genes, more for genes
with less information. And it fits a negative binomial model to each gene, with one
coefficient for each column of the design. The design was chosen at the start, so nothing
else needs to be said here.

## Step: Build the results table.

The results are for the last variable of the design, `dex`, treated over untreated. For each
gene the table gives the mean of its normalized counts over all samples (`baseMean`), the
change as a log2 fold change, its standard error, the Wald statistic (the change over its
standard error), the p-value of the test that the change is 0, and the adjusted p-value. A
log2 fold change of 1.5 means the gene's expression is 2^1.5, about 2.8 times, as high with
the treatment. Because the design holds the cell line, each change is the one seen within
the cell lines, not across them.

Naming the factor and its two levels, `dex`, `trt` and `untrt`, gives the same table. At a
false discovery rate of 10%, 2,361 genes rise and 2,019 fall. Another 646 genes have so few
reads (a mean below 12) that leaving them out of the adjustment finds more of the rest; their
adjusted p-value is missing.

## Step: Lower the false discovery rate.

A list at 5% rather than 10% is stricter. Telling the test the level, rather than only
cutting the adjusted p-values at it, lets it choose the genes it leaves out for that level:
3,602 genes are found.

## Step: Raise the fold change threshold.

A gene can change surely and still change little. A threshold of 1 tests whether the change is
larger than 2 times either way, not merely different from 0: 240 genes pass. This is not the
same as cutting the list at a fold change of 2 afterwards, which would not say how sure each
change is to be larger than that.

## Step: Compare two cell lines.

The same fit answers other questions. Cell line N061011 against N61311 is the coefficient
`cellN061011` minus `cellN61311`, both measured from the reference cell line: 843 genes are
higher in N061011 and 620 lower, at 10%.

## Step: Correct for multiple testing.

Of 16,637 genes tested, 5,069 have a p-value below 0.05. If dexamethasone changed no gene at
all, 5% of them, about 832, would still fall below 0.05 by chance: up to 16% of the list. The
Benjamini-Hochberg adjustment turns each p-value into the false discovery rate of the list
that ends at that gene. Taking the genes with an adjusted p-value below 0.1 means accepting
that about a tenth of them may be false: 4,380 genes.

## Step: Find the strongest changes.

Sorted by their change, the significant genes that fall most fall about 13 to 53 times
(log2 fold changes of -3.7 to -5.7), and the one that rises most rises more than 1,000 times.
Most of these have few reads: an untreated sample with no reads and a treated one with fifty
make a large change with a large standard error. A gene like ENSG00000109906, with a mean of
437 reads, a change of 6.4 and an adjusted p-value below 10^-90, is the surer finding. The
next lessons draw these genes and give them names.

## Exercises

1. Test for changes larger than 2^0.5, about 1.41 times, either way. How many genes pass at
   10%?
2. Compare cell line N080611, the one that stood apart in the PCA, with N61311. How many
   genes differ at 10%?
