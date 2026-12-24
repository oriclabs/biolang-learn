# Look inside a Seurat object

**The question.** A colleague sends you a Seurat object. What is in it, and how do you get at it?

**Why it matters.** Many published single-cell studies share their result as a `.rds` file made by Seurat. It holds the counts, the groups, the map and more, all in one file. Once you can open one, you can check a finding or look at a gene of your own.

**The goal.** Follow the twelfth lesson of Harvard's single-cell course, a tour of a Seurat object. Each step shows one part of the object, and the last three draw the plots Seurat users rely on.

## What you will learn

- What assays and layers are, and which one to use for what.
- How to find a gene, a cell, a group or a component in the object.
- Which plot answers which question.

## Data

| File | What it holds |
|---|---|
| `seurat_integrated.rds` | the course's own result: 29,629 blood cells in 16 groups |

This is the file of lesson 11. `sc.load_seurat` opens it without R. It is 2.25 GB, so you need about 8 GB of free memory.

## Step: List the cells and the genes.

Each cell has a barcode, with the name of its sample in front. The table of the cells must list them in the same order as the counts, or every later result would be about the wrong cell. The program checks this.

## Step: Rename the groups.

Each cell belongs to a group with a number. Once you know what a group is, give it its name. Here groups 2 and 4 become one type, `CD14+ monocytes`, as you found in lesson 11. Keep the numbers as well, so that you can go back.

## Step: Change the variable genes.

The samples were joined on their 3,000 most variable genes. The course shows how to leave genes out of that list. Its example takes out seven mitochondrial genes, because they say more about the state of a cell than about its type.

## Step: Go through the assays and layers.

An **assay** is one version of the data:

| Assay | What it holds | Use it for |
|---|---|---|
| `RNA` | the counts of all 14,065 genes | looking at a gene, comparing groups |
| `SCT` | the values after SCTransform | the steps up to the join |
| `integrated` | the joined values of 3,000 genes | components, map and groups |

Each assay has **layers**: `counts` as they were measured, `data` after normalizing, and `scale.data`, in which each gene has a mean of 0.

The table of `PTPRC` shows why you must know which one you have. The sixth cell has 0 in `RNA`, but -0.91 in `integrated`. The joined values are below 0 when a cell shows less than expected, so they aren't counts any more.

## Step: Read the components and the map.

Each cell has a score on every principal component, and each gene has a weight. The map has two numbers for each cell. All of these are plain tables, so you can compute with them.

## Step: Draw the cells on the map.

Colour the cells by a label. First by the renamed groups:

![The renamed groups](figures/map.png)

By sample:

![The two samples](figures/map_by_sample.png)

With a panel for each sample, coloured by phase:

![Phases in each sample](figures/map_phase_split.png)

In the second figure the treated cells were drawn last and cover the others. That is why the third has two panels.

## Step: Draw genes on the map.

![Two genes](figures/genes.png)

In a crowd, a cell without the gene can cover one with it. So draw the highest values last, and set all below the lowest tenth to grey:

![Two genes, highest values on top](figures/genes_ordered.png)

The second picture stands out more, but it also makes a gene look more common than it is. With group names on it:

![FCGR3A with the names of the groups](figures/gene_labelled.png)

## Step: Compare two values, and two cells.

Each dot is a cell, with one mitochondrial gene across and the whole mitochondrial share upwards:

![A mitochondrial gene and the mitochondrial share](figures/scatter.png)

Now each dot is a gene, and the axes are two cells:

![Two cells compared](figures/two_cells.png)

The title is the correlation, 0.44. One cell is a T cell and the other a monocyte. The dots lie on lines, because one, two or three molecules can only give a few different values.

## Step: Compare the groups.

Violins show how a gene spreads in each group:

![CD14 and CD79A in each group](figures/violins.png)

Four genes in the two samples, without the dots:

![Four genes in each sample](figures/violins_sample.png)

`IFIT1` answers to interferon, and only the treated cells show it.

A ridge plot shows the same as violins, lying down:

![CD3D in each group](figures/ridges.png)

The tall peak at 0 is the cells without the gene. Look for the hills to its right: groups 1, 3, 5, 6, 8 and 15 have one.

A heatmap of a component shows the genes that weigh most on it, for all cells in the order of their score:

![Genes of the first component](figures/component_heatmap.png)

And a heatmap by group shows every cell as a thin column:

![Six genes in every cell](figures/heatmap.png)

The dot plot of lesson 11 completes the set.

| Question | Plot |
|---|---|
| Where are the cells of a group? | map of labels |
| Where is a gene shown? | map of a gene |
| How does a gene spread in each group? | violins or ridges |
| Which genes set the groups apart? | dot plot or heatmap |
| Do two values go together? | scatter plot |

## Common mistakes

- **Comparing genes with the joined values.** Use the `RNA` assay for that.
- **Trusting the order of the colours.** Cells drawn last hide those below. Split the plot, or change the order, before you conclude anything.
- **Overwriting the numbers of the groups.** Save the names in a column of their own.

## Exercises

1. What are the last five genes of the `RNA` assay?
2. Which five genes end the list of variable genes, once the mitochondrial ones are out?
3. In how many cells does the `SCT` assay hold a value above 0 for `PTPRC`?
