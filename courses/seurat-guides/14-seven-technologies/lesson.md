# Seven technologies, one map

**The question.** The same kind of blood cells was measured with seven technologies. Can they be put on one map, and which of three methods does it best?

**Why it matters.** Public data come from many laboratories and machines. A technology leaves its own mark on every cell, and that mark can be stronger than the difference between types of cells.

**The goal.** You bring nine batches together in three ways, CCA, RPCA and Harmony, and learn to judge the result.

## What you will learn

- How to see that a map shows technologies and not types of cells.
- What sets the three methods apart.
- How to compare groups made in different ways.
- Why a map can be upside down and still be right.

## Data

Blood cells measured with seven technologies in one study (Ding and others, 2020). Two of the seven are versions of the same one (10x Chromium v2 and v3), and v2 was used for three batches, so there are nine batches. We keep the 10,434 cells in which more than 1,000 genes were seen. The authors named the type of each cell.

## Step: Load cells measured with seven technologies.

The batches are of very different size: 2,866 cells of the largest, 350 of the smallest. The table `methods.csv` lists them.

## Step: Group the cells without bringing the technologies together.

As in the lesson Two samples, one map, the variable genes are chosen within each batch and then combined. The rest is the usual way to groups and a map.

![Without integration](figures/apart.png)

The left map falls apart by technology. Of the 48 groups, 28 are made up almost entirely of one batch. On the right, B cells lie in several islands, one for each of the larger batches. Without the names of the types, we would take them for different cells.

## Step: Bring the technologies together in three ways.

All three methods move the components and leave the genes as they were measured.

- **CCA** looks for what two batches have in common, then for pairs of cells that are each other's nearest neighbours: anchors. It moves cells the most. Use it when the batches differ strongly.
- **RPCA** looks for anchors too, but in the components of each batch. It is faster and more careful: cells that have no partner tend to stay where they are.
- **Harmony** needs no pairs. It makes soft clusters in which every batch should be present, and takes the mark of the batch away in each, again and again until little changes. It is the fastest here.

The table `ways.csv` shows how widely the cells spread along the first three directions with each method.

## Step: Group the cells again and compare.

![CCA](figures/cca.png)

![RPCA](figures/rpca.png)

![Harmony](figures/harmony.png)

In each figure, look at the first two maps. On the left the technologies should be mixed; in the middle the types should stay apart. All three do both. The groups are 26 with CCA, 26 with RPCA and 24 with Harmony, where there were 48.

Now a gene that we know. `CD8A` marks cytotoxic T cells:

![CD8A in three groupings](figures/violins.png)

Without integration, the gene shows up in many groups, because each batch has cytotoxic T cells of its own. After integration, a few groups hold them.

It also helps to colour one method's groups on another method's map:

![CCA groups on three maps](figures/three-maps.png)

On the left, one colour is spread over several islands: these are cells of one type that the technologies had pulled apart. In the middle and on the right, each colour stays together, although the map was made from another method. When two methods agree without knowing of each other, you can trust the group more.

## Step: Join the layers again.

Seurat splits the counts by batch for this work and joins them again before genes are tested. In BioLang the cells stay one object, and only the name of the batch is handed over.

## Common mistakes

- **Choosing the method that mixes best.** Too much mixing is a mistake as well: it can merge types. Look at both maps.
- **Correcting what you want to study.** If each batch is one condition, the method cannot tell the batch from the condition.
- **Testing genes on integrated values.** Integration is for groups and maps. Compare genes with the measured, normalized values.
- **Reading meaning into up and down.** A UMAP has no fixed direction. A tiny change of the input can turn it over.

## Exercises

1. Without integration, in how many of the 48 groups do at least nine of ten cells come from one batch?
2. How many such groups are left after Harmony?
3. In how many of Harmony's groups do at least nine of ten cells have the same type?
