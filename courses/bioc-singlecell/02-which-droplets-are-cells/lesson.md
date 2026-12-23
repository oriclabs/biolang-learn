# Which droplets are cells?

**The question.** The machine made 522,554 droplets. Which of them hold one healthy cell?

**Why it matters.** Most droplets are empty, some hold a cell that has burst, and a few hold two cells. An empty droplet
or a pair of cells kept by mistake can later look like a new cell type.

**The goal.** Go from every droplet of one mouse embryo sample to the cells worth keeping, then find the genes that tell
these cells apart and draw them on a map.

## What you will learn

- How to tell a cell from a droplet that caught only loose RNA.
- Three measures of a cell's quality, and how to set limits from the data itself.
- Why counts are divided by a size factor and put on a log scale.
- How to choose genes, reduce them to a few dimensions and draw a map.
- What doublets are, and why two programs find different ones.

## Data

| File | What it holds |
|---|---|
| `raw-5.rds` | counts of 29,453 genes in every droplet of sample 5 |
| `genes.rds` | the identifier and the symbol of each gene |
| `counts-5.rds` | the same sample with the cells that the authors kept |
| `raw-7.rds` | every droplet of sample 7, for the exercises |

This is sample 5 of the lesson before: cells of a mouse embryo of day 8.5.

## Step: Read every droplet.

The table has 15 billion places, and 99.9% of them are 0. Stored without its zeros it fits in a few hundred megabytes.
Never write such a table out in full.

## Step: Rank the droplets.

The droplets are sorted by their total count, highest first. The curve stays high, falls off a cliff and goes on low. The **knee**
(24,452 counts) is where the fall begins, the **inflection** (5,028) where it is steepest. Droplets left of the cliff surely
hold cells. The median droplet has a total of 2: nearly all are empty.

A limit at the knee would be simple, but it loses small cells, which have little RNA.

## Step: Ask which droplets differ from the soup.

RNA from burst cells floats in the liquid, and every droplet catches some of this **soup**. Droplets with 100 counts or fewer
show what it is made of. Each larger droplet is then compared with it: could these counts have been drawn from the
soup? The program draws 10,000 droplets from the soup by chance to find out. Those that differ (at most 0.1% false among them), and all above the
knee, are called cells.

BioLang calls 3,395 and R calls 3,396. The draws are random, so the number moves a little: with other seeds R itself gives 3,383 to 3,401.

## Step: Measure each cell.

"Holds a cell" does not mean "holds a good cell". Three measures help:

- **Total count.** Low when much of the RNA was lost.
- **Genes found.** Low for the same reason, or when a few genes take all the counts.
- **Share from mitochondria.** A cell with a broken wall loses its loose RNA but keeps its mitochondria, so the share rises.

The course asks the Ensembl database which genes lie on the mitochondrial chromosome. In this list they are the 13 whose
symbols start with `mt-`, so the names are enough here.

## Step: Set the limits.

A fixed limit such as "10% from mitochondria" does not suit every tissue. Here the data set the limits: the
median, and three times the usual distance from it (the **MAD**, which a few odd cells hardly change). Totals and genes
are judged on a log scale. A cell is kept with at least 5,389 counts, at least 2,726 genes and at most 4.3% from
mitochondria: 2,474 cells. With 2.5 times the distance it would be 2,441.

Look at the figures before you trust a limit. In the last one, cells with a high share from mitochondria have low totals: they are
damaged. If you see a group with a high share *and* high totals, those may be healthy cells that need much energy, such as heart muscle.

## Step: Make the cells comparable.

One cell gave 7,000 counts and another 83,000, mostly because more of its RNA was caught. Each cell's **size factor** is
its total divided by the mean total. The counts are divided by it and put on a log scale, `log2(x + 1)`, so that a doubling counts the
same for a rare gene and for a common one.

## Step: Find the genes that vary.

Most genes say nothing about cell types. Useful ones vary more than others with the same mean, so a curve is drawn through
the variances, and the 1,000 genes farthest above it are chosen. The first are Hba-x, Hbb-bh1 and Hba-a1: haemoglobin, on in
the cells of the blood and off in the rest.

If your cells come from several samples, do this within each sample. Otherwise you choose the genes that differ between samples.

## Step: Reduce to 25 dimensions.

Genes that belong together rise and fall together, so 1,000 genes hold far fewer than 1,000 facts. **Principal
components** sum them up; the first 8 hold 48.2% of the variance. Coloured by total count, the cells show no clear order, which is good: depth no
longer sorts them. Coloured by Hba-x, the group on the right is blood.

## Step: Draw a map.

**t-SNE** and **UMAP** put cells that are near each other in 25 dimensions near each other on paper. Use them to look, not to measure. The
distance between two groups, their size and their place mean little, and another program or seed turns and moves
them. The maps of BioLang, R and Python therefore differ, while their groups are the same kind of groups.

## Step: Map the authors' cells the same way.

The authors kept 2,411 cells and we keep 2,474. A map of theirs shows much the same groups, so our limits did not
lose one.

## Step: Look for doublets.

Two cells in one droplet are a **doublet**. To find them the program adds up random pairs of cells. A
real cell whose neighbours are mostly such made-up pairs is likely a pair itself.

| Program | Method | Doublets |
|---|---|---|
| BioLang | Scrublet's method | 8 |
| Python | Scrublet | 6 |
| R | scDblFinder, which learns from several measures | 74 |

This is a real difference, not rounding. All but one of BioLang's 8 are among R's 74. Scrublet calls only the clear cases, two
unlike cells together. scDblFinder also uses how many doublets to expect, and calls more. It isn't sure of
them either: with another seed it repeats about 60 of its 74. In all three the doublets have a higher total and more genes than other cells.

Do not delete them at once. Mark them, and look later whether a cluster is made of them.

## Common mistakes

- **Taking the knee as a limit.** Small cells are lost.
- **Copying limits from another study.** Tissue and method change what is usual.
- **Removing doublets by a high total alone.** Some cell types are large.
- **Reading distances off a t-SNE or UMAP.**
- **Looking for doublets in joined samples.** Two cells from different samples never share a droplet: look in each sample alone.

## Your own data

1. Start from the *raw* matrix of Cell Ranger (`raw_feature_bc_matrix`), not from the filtered one, to test the droplets yourself.
2. Mitochondrial genes start with `MT-` in human and `mt-` in mouse.
3. Draw the three measures for each sample separately, and set the limits for each sample.
4. Write down how many cells each step removed.

## Exercises

1. How many droplets of sample 7 hold a cell?
2. How many of them are left with the limits of this lesson?
