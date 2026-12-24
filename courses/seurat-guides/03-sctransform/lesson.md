# Normalization with a model of each gene

**The question.** One cell gave 5,000 molecules, its neighbour 2,000. How much of the difference between them is biology?

**Why it matters.** Dividing by the total of the cell treats all genes alike. But a rare gene and a common gene do not react alike to more sequencing. What is left of the technique then shows up as false differences between cells.

**The goal.** You normalize 2,700 blood cells with a model of each gene, group them again and see finer groups than in the first lesson.

## What you will learn

- What SCTransform does in place of three steps: normalizing, scaling, choosing genes.
- What a residual is, and what corrected counts are.
- Why you may use more components afterwards.
- Why a map can move while the groups stay.

## Data

The same 2,700 blood cells of a healthy donor as in the first lesson, before any filter.

## Step: Load the counts.

All cells are kept this time, as in the guide.

## Step: Normalize with a model of each gene.

For each gene, SCTransform asks: given the total of this cell, how many molecules would you expect? The answer comes from a count model with two numbers per gene, its level and its spread. Genes of about the same level share what they know, so that a single gene is not fitted too closely.

What matters is the **residual**: how far the count is from what was expected, measured in units of the usual spread. A residual of 0 means "as expected". Genes with a high variance of residuals differ between cells for more than technical reasons. The 3,000 highest are kept.

The share of mitochondrial counts is taken out as well, as it says more about the state of a cell than about its type.

The top of the list are genes of monocytes (`S100A9`, `LYZ`), killer cells (`GNLY`, `NKG7`) and B cells (`IGLL5`).

You also get **corrected counts**: what each cell would have shown at the usual depth. They are whole numbers again, and good for plots and tests. In the table, a cell with a low total rises and one with a high total falls.

## Step: Group the cells and draw the map.

The first lesson took 10 components. Here the guide takes 30. Later components now carry less of the technique, so more of them help.

![Twelve groups on the map](figures/map.png)

## Step: Look at the known genes.

![Eight known genes in the twelve groups](figures/violins.png)

![Genes of T cells on the map](figures/t-cells.png)

![Genes of other cells on the map](figures/other-cells.png)

Compared with the first lesson, there is more to see:

- Three groups with `CD8A`: one of them with `CCR7`, which marks cells that have not met their target yet.
- CD4 T cells split by `S100A4` (experienced) and `CCR7` (not yet).
- `TCL1A` and `FCER2` in only a part of the B cells.
- Killer cells with `XCL1` and little `FCGR3A` beside those with much `FCGR3A`.

## Common mistakes

- **Normalizing twice.** SCTransform starts from raw counts. Do not normalize or scale before it.
- **Testing on residuals.** Use the corrected counts to compare groups.
- **Reading distances on a map.** Here the map moves when the ninth digit of its input changes, even in Seurat itself. The groups do not.

## Exercises

1. In how many groups is the mean of `CD8A` above 0.5?
2. Which group has the most `TCL1A`, and how many cells has it?
3. How many of the ten genes at the top would the method of the first lesson also have in its top ten?
