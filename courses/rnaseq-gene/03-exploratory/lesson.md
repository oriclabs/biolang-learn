# Transform the counts, then compare the samples

**The question.** Before testing any gene, do the eight airway samples look as the design
says they should: treated apart from untreated, and each donor's pair close together? Or
does one sample stand out?

**Why it matters.** A sample that was swapped, failed or comes from a strong batch shows up
here, before it distorts every test. And the plots tell which differences are largest: if the
treatment is not among them, few genes will reach significance.

**The goal.** The genes with enough reads, their counts made comparable by the VST and the
rlog, and the samples compared four ways: by distances, by principal components, by
generalized PCA of the raw counts, and by multidimensional scaling.

## What you will learn

- Leave out genes with too few reads to tell anything.
- See why counts are transformed before they are compared, and what the VST and the rlog do.
- Measure how far apart samples are, on transformed levels and on raw counts.
- Place the samples on a plane by PCA, GLM-PCA and MDS, and read what the axes say.

## Data

The airway experiment summarized to genes, `gse` from the airway data package, made into the
DESeqDataSet of the previous lesson: whole counts, Salmon's transcript lengths, and the design
`~ cell + dex` with untreated as the reference.

## Step: Pre-filter the dataset.

Of 58,294 genes, many have no reads at all, or a handful in one sample. They cannot show a
difference and only slow every later step down. A gene stays if at least four samples, the
size of the smallest group, have 10 reads or more: 16,637 genes stay. The filter looks only at
the counts, not at which samples are treated, so it cannot favour any comparison.

## Step: See how the spread of counts grows with their mean.

Counts that follow a Poisson distribution with a larger mean also spread more: their standard
deviation is the square root of the mean. Simulated counts with means from 0.1 to 100 show it,
each gene's standard deviation against its mean, counted in hexagons, with the running median
in red. The usual remedy, the logarithm of the count plus 1, overdoes it: after it the
spread is largest for counts of a few reads, because the difference between 0 and 1 read becomes as large
as between 1,000 and 2,000. Distances or principal components of such values are led by the
noisiest genes, the ones with the fewest reads.

## Step: Transform the counts.

Two transformations of DESeq2 make the spread about the same at every mean. The variance
stabilizing transformation (VST) uses the curve of dispersion against mean that DESeq2 fits:
for genes with many reads it is close to log2 of the normalized count; for genes with few it
pulls the values together. It fits its curve to 1,000 genes spread over the range of means,
which makes it fast. The regularized logarithm (rlog) fits each gene's log counts with a
penalty that pulls each sample towards the gene's mean, the more so the fewer the reads. It
gives a similar result and takes longer.

Both are told the design (`blind = FALSE` in R): the curve then comes from the variation
within the groups, not from the treatment itself. That is right when, as here, most genes are
not expected to change much. Both are on the log2 scale and take Salmon's transcript lengths
into account, as DESeq2 does when the counts come from tximeta.

## Step: Compare two samples after each transformation.

The first two samples against each other show the difference. On the log scale, genes with
few reads fan out widely near the origin. After the VST no value is below about 8: genes
with few reads are pulled together at the low end. After the rlog, the cloud narrows towards
its low end. In both, what is left is the spread genes with enough reads
really have.

## Step: Measure the distances between samples.

The Euclidean distance between two samples sums the squared differences of their VST levels
over all genes. The heatmap shows all of them, the samples ordered by clustering, darker for
closer. The treated samples cluster together, as do the untreated ones. Seven of the eight samples have their
nearest neighbour among those with the same treatment; SRR1039517, treated, is nearest to
its own cell line's untreated sample.

## Step: Measure the Poisson distances.

The Poisson distance of Witten (2011) works on the raw counts instead. It first raises them to
the power under which they fit a Poisson model best, 0.5757 here, then for each pair of
samples measures how much worse a model with no difference between them fits. It takes
sequencing depth into account by itself. The heatmap shows the same two groups.

## Step: Draw the PCA plot.

Principal component analysis turns the samples' levels onto new axes, the first along the
largest differences between samples, the second along the largest that remain. DESeq2's
`plotPCA` uses the 500 genes whose VST levels vary most. The first component, 52% of the
variance, separates treated from untreated; the second, 22%, separates cell line N080611
from the others. Coloured by both treatment and cell line together, each of the eight groups
is one sample, which is hard to read; colour for one and shape for the other is clearer.

A component's sign means nothing: any program may give it the other way round. The programs
here turn each component as R gives it, sample SRR1039508 on the negative side.

## Step: Draw the generalized PCA plot.

Generalized PCA (Townes and others, 2019) fits the raw counts directly, as Poisson with a mean
that depends on each gene, each sample's depth and a few factors per sample, so nothing has to
be transformed first. Its two factors show the same picture: the treatment on the first,
N080611 on the second. R's `glmpca` starts from random values and by default stops early, at
a different place each run; here it runs until the fit stops improving, and its factors are
turned onto their principal axes, so that every program finds the same answer.

## Step: Draw the MDS plots.

Multidimensional scaling places the samples on a plane so that the distances on the page are
as close to the measured ones as two dimensions allow. From the VST distances it gives what
the PCA gave, since both rest on Euclidean distances; from the Poisson distances, a similar
plot made from the raw counts.

The VST or the rlog is for looking at the samples; the tests of the next lessons use the raw
counts, as DESeq2's model needs them.

## Exercises

1. How many genes have 10 reads or more in every sample, rather than in four?
2. Which sample is farthest from SRR1039508 by Poisson distance, and how far?
