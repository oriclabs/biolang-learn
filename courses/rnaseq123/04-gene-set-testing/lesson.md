# Which gene sets change between basal, LP and ML cells?

**The question.** Thousands of genes change between the three cell types. Do they belong to known
pathways and signatures, and which of those change most?

**Why it matters.** A list of genes is hard to read one gene at a time. Curated gene sets, from
pathway databases and from earlier experiments, put the changes in terms of what is already
known. Genes of a set tend to change together, so a test that treats them as independent finds
sets that are not there.

**The goal.** For each of the three comparisons, the c2 gene sets of MSigDB ranked by camera's
test, with the direction of each; and a barcode plot of two sets from an earlier study of the
same cells.

## What you will learn

- Read gene sets saved as R data.
- Test each gene set against the other genes in one comparison with camera, allowing for the
  correlation between a set's genes.
- Draw a barcode plot of where a set's genes fall in the ranking, with its enrichment worm.

## Data

The same nine samples as in the lessons before: counts of 27,179 genes in basal, luminal
progenitor (LP) and mature luminal (ML) cells of the mouse mammary gland (Sheridan and others
2015, GEO GSE63310). The gene sets are the c2 collection of MSigDB 5.1, curated from pathway
databases, publications and experts, with their human genes changed to mouse Entrez IDs by WEHI;
the workflow's package keeps them in mouse_c2_v5p1.rda.

## Step: Read, filter and normalise the counts, and fit the model.

As in the lessons before: 16,624 genes, libraries scaled by TMM, and voom's log counts and
weights with a mean for each cell type and an effect for each lane.

## Step: Read the gene sets.

The file holds 4,726 sets, each a list of Entrez IDs. All but one have at least one gene among the
16,624 kept; camera leaves out the one that has none, as limma's ids2indices() does.

## Step: Test each gene set with camera.

camera (Wu and Smyth 2012) asks whether a set's genes rank higher or lower than the other genes. It
turns each gene's moderated t into a normal deviate and compares the set's mean with the others'
in a t test, inflating the set's variance for the correlation between its genes: by
1 + (size − 1) × 0.01 unless another correlation is given. Lim and others' mammary stem cell
sets lead both basal comparisons, up and down as their names say, and their mature luminal sets
lead LP against ML: 172 genes up in mature luminal cells (the DN set is Up here, because the
comparison is LP against ML) and 204 down.

## Step: Draw a barcode plot.

The genes in order of their t statistic of LP against ML, lowest on the left. The bed is blue where
t is below −√2 and pink where it is above √2. A bar marks each gene of the mature luminal up set
(red, above) and down set (blue, below); three genes in both are drawn with the second set. The
worms show how much more often the sets' genes are found at each place than their share of all
genes: the up genes gather where t is lowest, the down genes where it is highest, the other way
round from the sets' names because the comparison is LP against ML.

## Results

BioLang ranks the gene sets as limma's camera does, with the same sizes, directions and p-values
to about 11 digits, and draws the barcode plot as limma's barcodeplot draws it. The Python
reference, written from the paper and limma's help pages, agrees with both.
