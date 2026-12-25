# RNA cells name ATAC cells

**The question.** ATAC-seq shows which parts of the DNA are open in a cell. It does not show genes at work, so marker genes cannot name the cells. Can cells measured by RNA name them instead?

**Why it matters.** Types of cells are known by their RNA. Whoever has only open chromatin would otherwise have to name each group by hand.

**The goal.** You name 10,412 ATAC cells by RNA cells and then check the names. This works because both were measured in the same cells: the true answer is known.

## What you will learn

- How open chromatin becomes an activity for each gene.
- How to link two kinds of measurement that share only their genes.
- How sure a name is, and why a sure name is usually right.

## Data

- **pbmcMultiome:** blood cells in which RNA and open chromatin were measured together. We treat them as two separate experiments. The true pairing is used only for the check.
- **Fragments:** every piece of DNA that was read, with its place and its cell. The file is 2 GB.
- **Genes:** the places of all human genes, from Ensembl.

## Step: Prepare the genes and the open chromatin, each by itself.

RNA goes the usual way: normalize, scale, components, map. Open chromatin needs another way, because a place is either open or not:

- **TF-IDF** weighs down places that are open in nearly every cell.
- **LSI** finds components, as PCA does for genes. The first one mostly follows how deeply a cell was read, so it is left out.

![Both kinds of cells, each on its own map](figures/apart.png)

The RNA cells have names. The ATAC cells have none yet.

## Step: Turn open chromatin into activity of genes.

A gene at work usually lies in open DNA. So we count each cell's fragments in the gene itself and in the 2,000 bases before its start. The count is a rough guess of the gene's activity, and now both experiments speak of genes.

## Step: Name the ATAC cells by the RNA cells.

1. Canonical correlation finds what both have in common. PCA would mostly find how they differ.
2. Pairs of cells that are each other's nearest neighbours become **anchors**.
3. Each ATAC cell takes its name from the anchors near it. "Near" is measured on the cell's own LSI components, which know it best.

![The names given, and the true ones](figures/named.png)

## Step: Ask how sure and how right the names are.

Each name comes with a score between 0 and 1. Here the truth is known, so the score can be tested:

![Names given against true names, and the scores of right and wrong names](figures/right.png)

On the left, a dark square on the diagonal means a type was named as it should be. Mistakes mostly fall on close relatives, such as neighbouring kinds of T cells. On the right, right names have high scores and wrong names lower ones. In your own data, where no truth is known, a low score is the warning.

## Step: Draw both kinds of cells on one map.

The anchors can carry over values as well as names. Here they give each ATAC cell a guess of its RNA, and all cells go on one map:

![RNA and ATAC cells together](figures/together.png)

This map is for looking only. The guessed values come from the RNA cells, so a test on them would find what was put in.

## Common mistakes

- **Keeping the first LSI component.** It mostly tells how deeply a cell was read.
- **Trusting every name.** Look at the scores, and at types that exist in only one of the two experiments: such cells still get a name.
- **Testing the guessed RNA.** It is no measurement.

## Exercises

1. Which type has the smallest share of right names?
2. How many of the ATAC cells named "CD14 Mono" really are?
3. What share of the names is right among cells with a score above 0.8?
