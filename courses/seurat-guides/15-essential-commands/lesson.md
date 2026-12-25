# The commands of everyday work

**The question.** You have cells in an object. How do you get at a gene, a label or a few cells, and which command draws what?

**Why it matters.** A full analysis is mostly small steps: choose cells, change a name, look at a gene, draw it. Whoever has these at hand can answer a new question in a minute.

**The goal.** You have one page to come back to, with each command in BioLang beside Seurat's.

## What you will learn

- The standard steps in one line, with either way of normalizing.
- How to read names, labels, values and components out of the object.
- How to choose, split, merge and sum cells.
- The common plots and how to change their look.

## Data

- **pbmc3k:** 2,700 blood cells of a healthy donor. The type of 2,638 cells is known; 62 cells have none.
- **ifnb:** 13,999 blood cells, one half treated with interferon.
- **cbmc:** 8,617 cells of cord blood in which genes and proteins were measured.

## Step: Run the standard steps, with either way of normalizing.

Normalize, scale, find components, link neighbours, group, draw. In BioLang the steps are joined with `|>`, so the whole way from counts to a map fits into one line.

![The map after the usual normalization](figures/map.png)

With SCTransform, which fits a model to each gene, only the first step changes:

![The map after SCTransform](figures/map-sct.png)

The first way gives 9 groups, the second 13 at the same setting. More groups do not mean better groups: compare them with known markers.

## Step: Look into the object.

The object is a record. `cells.genes`, `cells.barcodes`, `cells.clusters` and `cells.umap` are simply its fields, and `col(cells.obs, "…")` reads what is known about each cell.

`sc.gene_values(cells, gene)` gives one gene in all cells, `sc.cell_values(cells, cell)` all genes in one cell. The table `values.csv` puts a component, a cell's number of genes and a gene side by side, as Seurat's `FetchData` does.

Labels are a list with one entry for each cell. Renaming a group is a change of that list. Here the two kinds of CD4 T cells become "T Helper cells".

## Step: Choose cells, split and merge.

A question about cells is a condition, and a condition can use anything: a gene, a component, a label.

- 344 cells are named B cells.
- `MS4A1`, a gene of B cells, is above 1.5 in 80 cells; 77 of them are named B cells.
- All 80 have a second component above 5, which is where the B cells lie.

The ifnb cells are split into two objects by treatment and merged again. The table `parts.csv` shows that no cell and no count is lost. The table `sums.csv` adds up the counts of each type in each condition: a first look at what interferon does to `ISG15`.

## Step: Draw the common plots.

Cells by their components, coloured by type. Cells without a type are grey and called NA:

![Components](figures/components.png)

One gene on the map:

![One gene](figures/gene.png)

Two values against each other. The number above is their correlation:

![Two values of each cell](figures/scatter.png)

Two cells against each other, a dot for each gene:

![Two cells](figures/cells.png)

A gene in each group, as violins or as ridges:

![Violins](figures/violins.png)

![Ridges](figures/ridges.png)

Two genes on one map. Yellow cells have both:

![Two genes at once](figures/two-genes.png)

The look can be changed without touching the data, for example the title or the background:

![A title of two lines](figures/titled.png)

![A dark background](figures/dark.png)

## Step: Use genes and proteins side by side.

A second measurement of the same cells is a second object with the same order of cells. So any value of one can be set against any value of the other:

![CD3E, the gene, and CD3, the protein](figures/protein.png)

Many cells carry the protein although no RNA of its gene was caught.

## Common mistakes

- **Forgetting cells without a label.** They are not a group. Seurat's `downsample` counts them in and then returns fewer cells of every type than you asked for. Leave them out first.
- **Mixing up counts, normalized values and scaled values.** Tests and plots use normalized values, sums use counts, components use scaled values.
- **Copying a cut-off from a guide.** The guide asks for `PC_1 > 5`. A component can change its sign between versions, and here that choice leaves no cell. Draw first, then set the cut-off.

## Exercises

1. How many cells named NK express `CCL5` above 2, after SCTransform?
2. Which type has the highest mean level of `LYZ`, after SCTransform?
3. How many counts does a treated B cell have on average in the ifnb data?
