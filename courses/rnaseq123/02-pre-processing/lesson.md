# How do raw counts become values that can be compared between samples?

**The question.** A count of 500 reads means one thing in a library of 20 million reads and
another in a library of 75 million. Many genes have hardly any reads at all. Before samples can
be compared, how are counts put on one scale, which genes are worth keeping, and do the samples
group as the experiment says they should?

**Why it matters.** Genes without reads add noise and nothing else to every later test. A
library that is deeper, or holds a few very busy genes, makes every other gene look lower in
it. And a sample that sits with the wrong group on an MDS plot is better found now than after
the testing.

**The goal.** The log counts per million of the genes with enough reads, scaled by TMM, and
an MDS plot on which the basal, LP and ML samples stand apart.

## What you will learn

- Turn counts into counts per million and their logs, and see what the small added count does.
- Leave out the genes with too few reads, as edgeR's filterByExpr decides.
- See the effect of filtering on each sample's density of values.
- Scale the libraries with TMM, and see what it does on an example with two distorted samples.
- Place the samples on an MDS plot by their leading log fold changes.

## Data

The same nine samples as in the first lesson: counts of 27,179 genes in basal, luminal
progenitor (LP) and mature luminal (ML) cells of the mouse mammary gland (Sheridan and others
2015, GEO GSE63310), with the gene symbols of org.Mm.eg.db.

## Step: Read in the counts and samples.

The counts are read as in the first lesson, with each sample's cell type and lane, and each
gene's symbol for the table of kept genes.

## Step: Transformations from the raw scale.

A count per million (CPM) is a count divided by its library's size in millions. Its log2 needs
a small count added first, since log2(0) has no value: 2 for a library of the mean size, and
in proportion for the others. A gene without reads then gets log2(2 / L), where L is the mean
library size in millions, 45.5 here: about −4.51, the lowest value of every sample.

## Step: Remove genes that are lowly expressed.

5,153 genes, about a fifth, have no read in any sample. filterByExpr keeps a gene when it
reaches 10 reads in a library of the median size (a CPM of about 0.2) in at least as many
samples as the smallest group has, here three, and has 15 reads in all. 16,624 genes are kept.

## Step: Plot the densities before and after.

Before filtering, each sample has a tall peak at the lowest log-CPM: the genes with few or no
reads. After it the peak is gone, and the samples' curves are much alike. The dotted line is
the log-CPM of the cutoff, log2(10 / M + 2 / L), with M the median library size.

## Step: Normalise gene expression distributions.

TMM (trimmed mean of M values) takes one sample as reference and compares each other sample
with it gene by gene, leaving out the genes that differ most and those with the most and fewest
reads. The weighted mean of what is left is the factor that scales that library. Here the
factors are between 0.89 and 1.09: these libraries were made alike. The workflow's example
shows more: the first sample keeps 5% of its counts and the second gets five times them, but
both keep their old library sizes. Their factors are then 0.058 and 6.08, and the boxplots, out
of line before, line up once the factors are used.

## Step: Unsupervised clustering of samples.

The distance between two samples is their leading log fold change: the root mean square of the
500 largest differences of log-CPM between them. Classical scaling places the samples so that
their distances on the plot are near these. On the first dimension, 74% of the variance, the
basal samples are far from the others; on the second, 12%, LP and ML part. Dimensions 3 and 4,
by lane, show no clear grouping: the lane matters little.

## Step: Explore the MDS plot interactively.

The workflow writes Glimma's page, where the dimensions are picked from a bar chart of the
variance each explains and each sample is named when the pointer rests on it. BioLang draws its
first view as one picture, each point carrying its sample, group and lane.

## Results

BioLang keeps the same 16,624 genes as edgeR, finds the same TMM factors and places the samples
where limma's plotMDS places them, with the same shares of the variance. The Python reference,
written from the methods' descriptions, agrees with both.
