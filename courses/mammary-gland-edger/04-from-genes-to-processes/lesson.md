# From genes to processes

**The question.** Hundreds of genes change when milk begins. What do they have in common?

**Why it matters.** Nobody can read a list of a thousand genes. But others have sorted genes by what they do. If many genes of one kind change,
that says more than any single gene.

**The goal.** Find the biological processes and published signatures behind the changes of the last lessons.

## What you will learn

- How to test whether a process is over-represented.
- How to test a set of genes without any limit for the single gene.
- How to read a barcode plot.

## Data

Reads of 27,179 mouse genes in twelve samples (Fu and others, 2015; GEO GSE60450). The samples are two kinds of cells of the
mammary gland, **basal** (B) and **luminal** (L), from virgin, pregnant and lactating mice. There are two mice for each of the six groups. The lessons follow [From reads to genes to pathways](https://bioconductor.org/packages/release/workflows/html/RnaSeqGeneEdgeRQL.html),
a workflow by the authors of edgeR, and compare the numbers it prints with ours.

The gene ontology comes from Bioconductor's packages for the mouse and for the terms. The signatures are the C2 collection of MSigDB, version 5.1,
translated to mouse genes by the Walter and Eliza Hall Institute.

## Step: Which genes belong to which process?

The **gene ontology** is a dictionary of processes, places and functions. A gene in "mitotic nuclear division" is also in "cell cycle", so the sets
overlap a lot.

The comparison is with the 15,665 genes we tested, not with all genes of the mouse. A gene that is not active in these cells could not have been found.

## Step: Which processes slow down when milk begins?

Of the genes that go down, 104 belong to the mitotic cell cycle. By chance it would be about 32. The cells stop dividing.

Of those that go up, many make cholesterol. Milk needs fat.

## Step: What if no gene is certain on its own?

The test above needs a list, and a list needs a limit. **camera** does without. It asks whether the genes of a set stand higher in the
ranking than the others. It also allows for genes of a set moving together, which makes them count for less.

We compare basal with luminal cells of virgin mice. The signatures at the top were published for exactly these kinds of cells, from other mice: the stem cell signature
is up, the opposite one down.

The workflow gives camera the counts. We give it the result of the test for each gene, and take the signatures
from another file, because the one the workflow names could not be reached. So the sizes and p-values are not the same. Still, the first four signatures of the workflow are all among
our first five. The R program takes the same input as ours, and there the numbers agree.

## Step: Where do the genes of a signature stand?

All genes are ranked by their change from left to right, and each bar is a gene of the set. The curve shows where the bars are dense. Red bars crowd at the
right, blue ones at the left: a clear case.

The second plot shows genes that control the last step of cell division, in virgin against lactating basal cells. The bars are a little denser at the right. Such a weak pattern is
typical, and often it is all there is.

## Step: How far are the numbers from those of the workflow?

The dictionary changes every few months. The workflow used a version a year younger than ours, so the sizes of the sets differ by a few genes, and the p-values by a factor of up to 6.
The processes at the top are the same ten.

With the same dictionary, BioLang and R agree in every digit shown. Note the version of the dictionary when you publish such a result.

One test of the workflow is missing here: **fry**, which rotates the data. BioLang does not have it yet. We also leave out the KEGG pathways, whose terms allow
free use for teaching and research only. There is no Python program, because edgeR and camera exist in R only.

## Exercises

1. How many of the signatures differ between basal and luminal cells, with an adjusted p-value below 0.05?
2. Which signature is at the top when lactating luminal cells are compared with pregnant ones?
3. How many signatures have their genes mostly down in that comparison?

## Common mistakes

- **Taking all genes as the background.** Then every process of active genes looks special.
- **Counting ten terms as ten findings.** "Nuclear division" and "mitotic nuclear division" are nearly the same genes.
- **Reading a term as a proof.** It says what the genes are known for, not what they do in your sample.
