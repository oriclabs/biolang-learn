# From counts to named groups of cells

**The question.** Which kinds of cells are in a drop of blood, when all you have is a table of counts?

**Why it matters.** This is the analysis almost everybody runs first on single cells. Most others begin with the same steps.

**The goal.** You follow the tutorial that Seurat's authors wrote for their package, from the counts to nine named groups. BioLang gives the same numbers as Seurat at each step.

## What you will learn

- How to leave out poor cells.
- What normalizing, scaling and components are for.
- How cells are put into groups and drawn on a map.
- How to find the genes that mark a group, and use them to name it.

## Data

2,700 white blood cells of a healthy donor, measured by 10x Genomics. The archive holds three files: the counts, the genes and the barcodes of the cells.

## Step: Load the counts.

A row is a gene and a column a cell. A count is the number of molecules of that gene seen in that cell. Most are 0, so only the others are stored.

Genes seen in fewer than 3 cells and cells with fewer than 200 genes are left out at once.

## Step: Keep the good cells.

![Three measures of each cell](figures/quality.png)

Three measures tell good cells from poor ones:

- **Genes seen.** Very few means an empty droplet or a poor cell. Very many can mean two cells in one droplet.
- **Molecules counted.** This goes up and down with the genes.
- **Share of mitochondrial genes.** A dying cell loses its other RNA first, so the share is high.

![Molecules and mitochondrial share](figures/counts-and-mt.png)

![Molecules and genes](figures/counts-and-genes.png)

Cells with 200 to 2,500 genes and less than 5% mitochondrial counts stay. These limits suit this sample. For your own, look at the plots first.

## Step: Normalize and find the genes that vary.

One cell was read more deeply than another. So each count is divided by the cell's total, multiplied by 10,000, and put on a log scale.

Most genes say little about the kind of cell. The 2,000 that vary more than expected for their level are kept for the next steps.

![Genes that vary more than expected](figures/variable-genes.png)

![The ten that vary most, named](figures/variable-genes-named.png)

## Step: Scale the data and find the components.

Scaling gives every gene the same weight: a mean of 0 and a variance of 1. Then principal components sum up genes that go up and down together.

![The genes that weigh most](figures/loadings.png)

![The cells on the first two components](figures/pca.png)

A heatmap shows what a component separates. The cells with the lowest and highest scores stand at the two ends:

![The first component](figures/component-1.png)

![Fifteen components](figures/components-1-to-15.png)

How many components should you keep? Look for the elbow, where the curve goes flat. Here that is near 10.

![The elbow plot](figures/elbow.png)

## Step: Group the cells and draw the map.

Each cell is linked to the cells most like it in the first 10 components. Cells with many links among them form a group. The map (UMAP) only draws the cells: the groups are not made from it.

![The nine groups](figures/map.png)

Don't read too much into the map. Close groups are often alike, but the distance between far ones means little.

## Step: Find the genes that mark each group.

Every gene is tested: is it higher in this group than in the others? `pct.1` is the share of the group's cells that show the gene, `pct.2` that of the others. A good marker has a high first number and a low second one.

You can also compare a group with a few others only, as here group 5 with groups 0 and 3. A second test, called ROC, says how well one gene alone would tell the group: 0.5 is a guess, 1 is perfect.

## Step: Draw the markers.

![Two genes of B cells](figures/violins.png)

![Counts of two genes on a log scale](figures/violins-of-counts.png)

![Nine known genes on the map](figures/genes-on-the-map.png)

![The ten strongest markers of each group](figures/heatmap.png)

## Step: Name the groups.

Biologists know these genes well, so the groups can be named:

| Group | Known genes | Cells |
|---|---|---|
| 0 | `IL7R`, `CCR7` | Naive CD4+ T |
| 1 | `CD14`, `LYZ` | CD14+ monocytes |
| 2 | `IL7R`, `S100A4` | Memory CD4+ T |
| 3 | `MS4A1` | B |
| 4 | `CD8A` | CD8+ T |
| 5 | `FCGR3A`, `MS4A7` | FCGR3A+ monocytes |
| 6 | `GNLY`, `NKG7` | NK |
| 7 | `FCER1A`, `CST3` | Dendritic cells |
| 8 | `PPBP` | Platelets |

![The cells with their names](figures/named.png)

![The same map with larger text](figures/for-print.png)

## Common mistakes

- **Copying the limits.** 2,500 genes and 5% suit this sample, not every one.
- **Too few components.** With 5 instead of 10, groups run together. If in doubt, take more.
- **Reading p-values as certainty.** The groups were made from the same genes that are tested, so the p-values are far too small. Use them to rank genes.

## Exercises

1. Use a resolution of 1.2 instead of 0.5. How many groups do you get?
2. Which three genes come first when you compare group 4 with group 6?
3. How many cells would you keep if you allowed 10% mitochondrial counts?
