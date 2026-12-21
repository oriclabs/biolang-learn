# How do the results look?

**The question.** The last lesson found more than four thousand genes that change with
dexamethasone. What do those changes look like: for one gene, for all of them at once, and
for the genes that vary most from sample to sample?

**Why it matters.** A table of thousands of p-values says little at a glance. Plots show
whether a gene's change is clear in every cell line, whether the large changes are real or
come from genes with few reads, and whether the test behaved as it should.

**The goal.** The counts of the gene that changes most surely, MA-plots of every gene's
change before and after shrinking the noisy ones, a histogram of the p-values, a heatmap of
the 20 genes that vary most, and a plot that shows why genes with few reads are left out of
the test.

## What you will learn

- Plot one gene's normalized counts by treatment and by cell line.
- Shrink noisy fold changes, and draw an MA-plot before and after.
- Read a histogram of p-values.
- Cluster the most variable genes in a heatmap with the samples' groups above it.
- See why filtering out genes with few reads finds more genes, not fewer.

## Data

The airway experiment summarized to genes, made into the DESeqDataSet of the earlier lessons
and fitted as in the last one: 16,637 genes with 10 reads or more in at least four samples,
the design `~ cell + dex`, and the variance-stabilized values of the third lesson.

## Step: Plot the counts of one gene.

The gene with the smallest adjusted p-value is ENSG00000189221. Its counts are divided by
each sample's normalization factor, so the samples can be compared, and 0.5 is added so a
count of 0 could still be drawn on a log scale. Untreated, the four samples have 254 to 519;
treated, 3,717 to 4,595: 9 to 15 times as many, in every cell line.

The second plot draws the same counts in colour by cell line, spread sideways where they
would overlap (a beeswarm). The third joins each cell line's two samples. The test compares
each cell line's treated sample with its own untreated one, and the lines show that
comparison: all four rise steeply, the cell line N061011 from the lowest start and by the
most.

## Step: Shrink the fold changes, and draw the MA-plot.

An MA-plot draws each gene's change (M, the log2 fold change) against its mean count (A), so
all 16,637 genes are seen at once. Genes with an adjusted p-value below 0.1 are blue.

A gene with few reads can show a large change by chance: an untreated sample with no reads
and a treated one with fifty. Shrinking pulls each change towards 0 as far as the gene's
counts leave it unsure. The prior used here is apeglm's: a Cauchy distribution, whose heavy
tails leave large changes that are well supported almost as they are. Its width is fitted
to all the genes, 0.44 here. After shrinking, the spread of grey points at the left of the
plot narrows, and 4 genes lie beyond ±5 instead of 11. The genes that change surely keep
their changes: ENSG00000189221 goes from 3.39 to 3.38.

The shrunken changes are for ranking and plotting. The p-values and adjusted p-values stay
those of the test.

## Step: Label one gene on the plot.

Circling a gene and writing its name next to it finds it among the others. The gene of the
counts plot sits high on the right: many reads, and a change of about 10 times.

## Step: Draw the histogram of p-values.

If no gene changed, the p-values would be spread evenly between 0 and 1. Here 5,069 of the
16,637 genes have a p-value below 0.05, a tall bar on the left, and the rest are close to
even: about 500 in each twentieth. A histogram that rises again towards 1, or has a hump in
the middle, would say the test is not right for the data.

## Step: Cluster the most variable genes.

The 20 genes whose variance-stabilized values vary most across the samples are clustered,
and so are the samples. Each value is shown as its difference from the gene's own mean, so
the colours say where a gene is higher or lower, not how many reads it has. The samples split
by treatment at the top of the tree; a block of 13 genes is higher in the treated samples,
and the others vary with the cell line instead: ENSG00000129824, RPS4Y1 on the Y chromosome,
is far lower in N061011 than in the other three, and ENSG00000123243 in N080611.

## Step: See why low counts are filtered.

The genes are split into seven bins by their mean count, and for each bin the plot gives the
fraction with a p-value below 0.05 in the test of a change larger than 2 times either way.
The first bin holds a single gene, the one with the smallest mean, so its bar says nothing.

A gene with very few reads cannot show a significant change, however large its true change
is, so bins of genes with means of a few reads have almost no small p-values. Here the third
lesson already removed the genes with fewer than 10 reads in four samples, so every bin left
has 2% to 4%, and the bins with the fewest reads are no worse than the others.

Leaving genes out that cannot reach significance costs nothing, and since the adjustment for
testing many genes depends on how many are tested, the genes that are kept need less evidence
to pass. This is independent filtering, which results() does by itself: it leaves out the
genes whose mean is below the threshold that gives the most adjusted p-values below alpha.
The filter is allowed because a gene's mean count says nothing about whether it changes; a
filter that looked at the change itself would make the p-values wrong.

## Exercises

1. Of the genes with an adjusted p-value below 0.1 and a mean count above 100, which has the
   largest shrunken change up, and how large is it?
2. How many genes with an adjusted p-value below 0.1 change more than 2 times either way once
   shrunk, and how many before?
