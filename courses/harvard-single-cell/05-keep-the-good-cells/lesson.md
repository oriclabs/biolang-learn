# Keep the good cells

**The question.** You have 31,444 barcodes that might be cells. Which of them are healthy single cells, and which are leftovers?

**Why it matters.** A dying cell loses its RNA through a torn membrane. Leave such cells in, and later they form a group of their own that looks like a new cell type. Throw away
too much, and a rare type of cell disappears.

**The goal.** Follow the fifth lesson of Harvard's single-cell course: measure every cell in four ways, look at the measures, set limits, and check the result.

## What you will learn

- What four numbers say about the quality of a cell.
- How to choose a limit from a figure.
- Why you should look at the numbers together.
- Why genes are filtered after the cells.

## Data

| Folder | What it holds |
|---|---|
| `ctrl_raw_feature_bc_matrix` | untreated cells |
| `stim_raw_feature_bc_matrix` | cells treated with interferon beta |

As in lesson 3, both samples are read, barcodes with fewer than 100 genes are left out, and the rest goes into one object.

## Step: Measure each cell.

| Measure | What it is | A bad cell has |
|---|---|---|
| `nCount_RNA` | molecules counted in the cell | few |
| `nFeature_RNA` | genes seen in the cell | few |
| `log10GenesPerUMI` | log of the genes, divided by the log of the molecules | a low value: the same few genes again and again |
| `mitoRatio` | share of the molecules that come from mitochondria | a high value |

**Why mitochondria?** They have their own small set of genes, whose names begin with `MT-` in people. When a cell tears, its RNA leaks out, but the mitochondria are too large to
get through. So a high share points to a dying cell. In mouse data the names begin with `mt-`.

## Step: Draw the measures.

**How many cells?** About 12,000 to 13,000 were expected in each sample, and we have more than 15,000. Some of them can't be good cells.

![Cells in each sample](figures/all_cells.svg)

**How many molecules?** We want at least 500 in a cell, which is the black line. Most cells have more than 1,000.

![Molecules in each cell](figures/all_umis.svg)

**How many genes?** One large peak is a good sign. The shoulder on its right can be a type of cell that uses more genes.

![Genes seen in each cell](figures/all_genes.svg)

**How varied is the RNA?** Good cells lie above 0.8. Red blood cells often lie below, because almost all their RNA is for one protein.

![Complexity of each cell](figures/all_complexity.svg)

**How much comes from mitochondria?** Good cells lie below 0.2. Almost all of ours do.

![Share of mitochondrial RNA](figures/all_mito.svg)

**All together.** Each dot is a cell. The good ones run along the blue line to the upper right. Cells at the lower left have little of everything, and the darkest dots, rich in mitochondrial
RNA, are among them. Cells at the lower right would have many molecules of few genes.

![Molecules, genes and mitochondria together](figures/all_joint.png)

## Step: Keep the good cells.

A cell stays if it passes all four limits:

- at least 500 molecules
- at least 250 genes
- a complexity above 0.8
- a mitochondrial share below 0.2

29,629 of 31,444 cells stay. No single number tells the whole story: a hard-working heart cell is full of mitochondria and perfectly healthy. So **set each limit loosely and
use them together**.

## Step: Keep the genes seen in ten cells or more.

Many genes are seen in no cell at all, or in a handful. They tell us nothing and slow everything down. 14,065 of 33,538 genes stay.

Do this **after** the cells are filtered. A gene that was seen only in dying cells is then removed as well.

## Step: Look again.

Draw the same figures with the cells that are left. This is the exercise of the course's lesson.

![Molecules in each cell that was kept](figures/clean_umis.svg)

![Genes in each cell that was kept](figures/clean_genes.svg)

![Molecules, genes and mitochondria of the cells that were kept](figures/clean_joint.png)

The left tails are gone, and nothing is left at the lower left. The shoulder on the right is still there. It is probably a real type of cell.

![Cells kept in each sample](figures/clean_cells.svg)

![Complexity of the cells that were kept](figures/clean_complexity.svg)

![Mitochondrial share of the cells that were kept](figures/clean_mito.svg)

Almost 15,000 cells in each sample are still more than expected. We could be stricter, but we don't have to be. Later lessons will show whether bad cells are left.

## What about two cells in one droplet?

Such **doublets** have more molecules than usual, but so do large cells. An upper limit would remove both. The course sets none, and looks later for groups that show the markers of two cell types at once. Tools such as Scrublet search
for doublets directly.

## Common mistakes

- **Copying the limits of another study.** Draw your own data first.
- **Throwing out cells for one number.** Look at the figure with everything together.
- **Forgetting the letter case.** Look for `MT-` in mouse data and you find nothing, so every cell looks healthy.

## Exercises

1. How many cells fail because of the number of molecules alone, whatever their other numbers are?
2. How many cells have a mitochondrial share of 0.2 or more?
3. Set the limit for genes to 500 instead of 250 and keep the other three. How many cells are left?
