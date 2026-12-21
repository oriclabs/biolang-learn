# Which genes change between basal, LP and ML cells?

**The question.** The samples of the three cell types stand apart on the MDS plot. Which genes
make them differ, by how much, and how sure can we be with three samples of each?

**Why it matters.** With 16,624 genes and nine samples, the variance of each gene is poorly
known, and low counts vary more than high ones. A test that ignores either calls the wrong genes;
one that handles both gives lists worth following up.

**The goal.** For each of three comparisons, the genes that change, with log fold changes and
adjusted p-values; the stricter list of genes that change beyond a doubling; and the plots
that show them.

## What you will learn

- Write a design matrix with a mean for each cell type and an effect for each lane, and the
  contrasts that compare the cell types.
- Use voom to turn counts into log-CPM with a precision weight for each.
- Fit a weighted linear model for each gene and moderate its variance, as limma's eBayes does.
- Count the genes that change, and test against a fold change with treat.
- Show the results on a Venn diagram, a mean-difference plot and a heatmap.

## Data

The same nine samples as in the lessons before: counts of 27,179 genes in basal, luminal
progenitor (LP) and mature luminal (ML) cells of the mouse mammary gland (Sheridan and others
2015, GEO GSE63310), with the gene symbols of org.Mm.eg.db and the chromosomes of
TxDb.Mmusculus.UCSC.mm10.knownGene.

## Step: Read, filter and normalise the counts.

As in "Data pre-processing": the 16,624 genes with enough reads are kept and the libraries are
scaled by TMM.

## Step: Creating a design matrix and contrasts.

The design has a column for each cell type, so each coefficient is that type's mean, and a
column for each lane after the first, L004. Each contrast weights the columns: Basal − LP,
Basal − ML and LP − ML.

## Step: Removing heteroscedascity from count data.

The variance of log-CPM falls as the count rises. voom fits the model to each gene, then draws
a lowess trend of the square root of each gene's residual standard deviation against its mean
log count (left). Each observation then gets a weight: one over the trend's value at its fitted
log count, to the fourth power. Low counts get small weights, high counts large ones. The
weighted fits, with each gene's variance moderated towards a common prior (0.938 on 4.37
degrees of freedom), leave no trend (right).

## Step: Examining the number of DE genes.

A gene is up or down when its Benjamini-Hochberg adjusted p-value is below 0.05: 9,506 genes
between basal and LP cells. So many change that treat asks for more: a log fold change beyond 1,
a doubling, tested against that interval. 3,647 genes pass for basal against LP, 3,831 for
basal against ML, and 2,782 for both; 11,928 pass for neither.

## Step: Examining individual DE genes from top to bottom.

Listed from the smallest p-value of treat, the top genes are 30 to 90 times lower in basal cells
than in LP cells: Clu, Cldn7, Rasef, Pkp2, Rhov and Basp1. Against ML cells, Rasef comes first.

## Step: Useful graphical representations of differential expression results.

The mean-difference plot shows each gene's log fold change against its mean log-CPM: the genes
up in red and down in blue, all more than a doubling away from zero. Glimma's page shows the
same plot with each gene named when the pointer rests on it, beside the log-CPM of the gene
picked; BioLang draws its view of Clu as one picture.

## Step: Draw a heatmap of the top genes.

The 100 top genes of basal against LP, as z-scores of each gene's log-CPM: blue below the
gene's mean, red above. The samples, clustered on the log-CPM, group by cell type, the basal
samples apart from the other two.

## Results

BioLang finds the same voom weights, prior variance, moderated t statistics and treat p-values as
limma, to about 12 digits, and so the same counts of changed genes and the same lists. The
Python reference, written from the methods' papers and help pages, agrees with both.
