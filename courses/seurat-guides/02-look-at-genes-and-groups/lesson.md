# Ways to look at genes and groups of cells

**The question.** The cells are grouped. How do you show which genes set the groups apart?

**Why it matters.** The same numbers can look convincing in one plot and weak in another. Knowing several plots helps you choose an honest one.

**The goal.** You draw the plots of Seurat's visualization guide, change their colours and look, and test a group of cells that you picked by hand.

## What you will learn

- Five ways to compare a gene between groups.
- How the colour scale of a map can hide or show a pattern.
- How to split a plot by a second label, such as treated and untreated.
- How to name groups and single cells in a plot.

## Data

The 2,638 blood cells of the first lesson, saved by Seurat's authors with their groups, names and map. It is an R file, which BioLang reads without R.

## Step: Load the finished object.

Each cell also gets a second label, `group1` or `group2`, drawn by chance. It stands for something like two treatments. Since chance decided it, any difference between the two is noise.

## Step: Compare one gene between the groups in five ways.

A **ridge plot** shows how the values spread in each group:

![Six genes as ridges](figures/ridges.png)

A **violin plot** shows the same upright, with a dot for each cell:

![Six genes as violins](figures/violins.png)

A **map** shows where the cells with the gene lie:

![Six genes on the map](figures/maps.png)

A **dot plot** fits many genes. The size of a dot is the share of cells with the gene, and its colour is the mean level:

![Six genes as dots](figures/dots.png)

A **heatmap** shows every cell as a thin line. Rare types would be too thin to see, so at most 100 cells of each type are drawn:

![Five genes in single cells](figures/heatmap.png)

`PTPRCAP` is missing in the heatmap. Only genes that vary were scaled, and it is not one of them.

## Step: Change what the colours of a map show.

![One gene with all its values](figures/one-gene.png)

A few very high values can make all others look pale. Setting the two ends of the scale, here 1 and 3, brings out more contrast:

![The same gene from 1 to 3](figures/more-contrast.png)

With several genes, quantiles suit each gene: the scale runs from the 10th to the 90th per cent of its values above 0.

![Two genes between their quantiles](figures/quantiles.png)

Do two genes occur in the same cells? Mixed colours show it. Yellow cells have both:

![Two genes at once](figures/two-genes.png)

![Two genes split by the second label](figures/split-maps.png)

## Step: Split a plot by a second label.

![Mitochondrial share in both groups](figures/split-violins.png)

![Six genes, each type split in two](figures/split-dots.png)

In the split dot plot, the colour says the group (grey or blue) and its strength the level. That is hard to read. For a careful comparison, take the violins.

![Cell types on the map](figures/umap.png)

![Cell types on the first two components](figures/pca.png)

A heatmap also holds a hundred genes:

![A hundred genes in 500 cells](figures/large-heatmap.png)

## Step: Change the look.

![With a title](figures/titled.png)

![On black, for a dark slide](figures/dark.png)

![Larger titles, no legend](figures/large-titles.png)

![On black with large text](figures/dark-large.png)

## Step: Name groups and single cells.

![Names on the groups](figures/named-groups.png)

![Names on the 20 cells at one end](figures/named-cells.png)

Two genes in one plot, with their correlation above:

![Two genes in every cell](figures/genes-together.png)

## Step: Test a group you chose by hand.

In Seurat you can draw a line round cells with the mouse. A program should give the same result each time, so here a rule chooses them: dendritic cells and CD14+ monocytes close to the middle of the dendritic cells. The 36 chosen cells are then compared with the other monocytes.

`FCER1A` comes first. It is a well-known marker of dendritic cells, so the rule caught the right ones.

## Common mistakes

- **Comparing colours between maps.** Each gene has its own scale, unless you set the ends.
- **Trusting the map alone.** Dots cover each other. A few cells drawn last can look like many.
- **Testing a group you drew by eye.** You chose it because it looked different. The p-values are then too small.

## Exercises

1. In which type do the most cells show `CD8A`, and in what per cent of them?
2. How many cells have both `MS4A1` and `CD79A`?
3. Which gene of the six has the highest mean in platelets?
