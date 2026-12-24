# Proteins and genes in one cell

**The question.** Do the proteins on a cell's surface tell the same story as its genes?

**Why it matters.** The gene of a surface protein is often read only a few times in a cell, or not at all. The protein itself is there in thousands of copies. Methods such as CITE-seq count both in the same cell.

**The goal.** You group cells by their genes, look at their proteins on the same map, and find markers of both kinds.

## What you will learn

- How to load a second kind of data for the same cells.
- Why proteins are normalized in another way.
- How a protein can be clear where its gene is hardly seen.
- How to plot two proteins against each other, as in flow cytometry.

## Data

8,617 cells from cord blood with 13 proteins measured beside the genes (Stoeckius and others, 2017). A few mouse cells were mixed in as a control. The last step uses 7,865 blood cells with 17 proteins from 10x Genomics.

## Step: Load the counts of genes and proteins.

Each file is a table with a line for each gene or protein and a column for each cell. Gene names begin with `HUMAN_` or `MOUSE_`. `sc.collapse_species` keeps all human genes and only the 100 strongest mouse genes.

Both tables must list the same cells in the same order. The program checks that.

## Step: Group the cells by their genes.

The usual steps give 21 groups. The proteins play no part yet:

![The groups](figures/groups.png)

## Step: Compare a protein with its gene.

Proteins are normalized with the centred log-ratio (`CLR`). Each count is compared with the typical count of the same cell. The usual method for genes assumes thousands of them, and here there are only 13.

`CD19` marks B cells. On the left is the protein, on the right its gene:

![CD19 as protein and as RNA](figures/cd19.png)

Both point to group 6, the B cells. But only 120 of these 342 cells have any `CD19` RNA. The protein is clear in all of them:

![CD19 protein by group](figures/cd19-by-group.png)

The table `proteins_by_group.csv` helps to name more groups. Groups 1 and 2 have much CD3 and CD4: helper T cells. Group 7 has CD3 and CD8: killer T cells. Group 0 has CD14: monocytes.

## Step: Find markers of a group among proteins and genes.

Group 6 is compared with all other cells, once by proteins and once by genes. `CD19` leads the proteins. Among the genes, `IGHM`, `CD79A` and `MS4A1` lead, all known from B cells.

The shares `pct.1` and `pct.2` are 1 for every protein. Antibodies stick a little to every cell, so a protein is never quite 0. For proteins, look at the change and not at the share.

## Step: Plot proteins against each other.

Two proteins on two axes separate cells as in flow cytometry:

![Pairs of proteins and a gene](figures/pairs.png)

- Top left: a cell has either CD19 or CD3, being a B cell or a T cell. The few cells with both are probably two cells in one droplet.
- Top right: the protein CD3 against its gene `CD3E`. Many T cells lie at the bottom: the protein is there, but the gene was not read.
- Below: CD4 against CD8, normalized on the left, as raw counts on the right. The counts go up to 10,000. Genes rarely come near that.

## Step: Do the same with a file from 10x.

Cell Ranger writes genes and proteins into one matrix. The third column of `features.tsv.gz` says which is which. After splitting them, the same plots can be drawn:

![Pairs of proteins in cells of an adult](figures/pbmc.png)

## Common mistakes

- **Normalizing proteins like genes.** One very common protein would push all others down.
- **Reading a low value as "present".** Every antibody has a background. The mouse cells show how high it is.
- **Comparing different proteins by their level.** Antibodies bind with different strength. Compare cells, not proteins.

## Exercises

1. CD56 marks natural killer cells. Which group has the highest mean, and how many cells does it have?
2. Which protein leads the markers of group 7?
3. What is the correlation between the protein CD8 and the gene `CD8A` over all cells, to two places?
