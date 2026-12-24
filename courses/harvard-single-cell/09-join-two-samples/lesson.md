# Join two samples

**The question.** The monocytes of your two samples lie 17 units apart. Can you bring them together without mixing up the types of cells?

**Why it matters.** The next lessons group the cells and compare treated with untreated ones of the same type. That only works if each group holds cells of both samples.

**The goal.** Follow the ninth lesson of Harvard's single-cell course: join the samples with Seurat's anchors, and compare the principal components before and after.

## What you will learn

- The four steps of joining samples in practice.
- How to check that it worked.
- What other methods there are, and when they fit better.

## Data

| Folder | What it holds |
|---|---|
| `ctrl_raw_feature_bc_matrix` | untreated cells |
| `stim_raw_feature_bc_matrix` | cells treated with interferon beta |

The program begins by keeping the good cells and genes, exactly as in lesson 5.

## Step: Transform each sample.

SCTransform runs on each sample alone and removes the effect of the mitochondrial share, as in lesson 7.

## Step: Find the anchors.

First, 3,000 genes are chosen that vary in both samples. Genes near the top of both lists come first. Then CCA finds directions that the samples share, and in that space each cell looks for its nearest cells
in the other sample.

Lesson 8 let each cell choose one nearest cell. Seurat lets it choose five, so a cell can have several buddies. Here 19,232 pairs remain. Each has a score between 0 and 1, which says how well the neighbours of the two cells agree.

This is the slowest step of the lesson.

## Step: Join the samples.

Every treated cell is moved by a weighted average of the anchors near it. The result is a new table of corrected values for the 3,000 genes. The counts themselves stay as they were.

A cell type found in only one sample gets no good anchors, so it should stay on its own.

## Step: Compare before and after.

Before:

![Cells before joining](figures/pca_before.png)

After:

![Cells after joining](figures/pca_after.png)

The colours now lie on top of each other, and the three lobes have become clear groups. The table measures it: the centres of the cells with `LYZ` were 17 units apart and are now 0.6 apart, although the cells
as a whole spread out more than before.

**A good overlap is not proof.** A method that throws all cells on one heap would score well too. So the later lessons also check that the known types of cells stay apart.

## Other ways

| Method | How it works | Good for |
|---|---|---|
| CCA anchors (here) | best buddies in a shared space | samples with the same types of cells |
| RPCA anchors | the same, in each other's principal components | many cells, or samples that share less |
| Harmony | moves the principal components in small steps | many samples, or several causes at once; it is fast |
| scVI | a neural network that is told the sample | very many cells; it is best with a graphics card |

A comparison of many methods found none that is best for all data ([Luecken and others, 2022](https://doi.org/10.1038/s41592-021-01336-8)). If your study is complex, with several laboratories, tissues or methods, try more than one.

Harmony works on principal components, so you can use it in place of the anchors: `harmony_integrate(scores, samples)` in BioLang, `RunHarmony()` in R.

## Common mistakes

- **Joining and never checking.** Draw the cells before and after, and follow a marker you know.
- **Using corrected values to compare genes.** They were made to look alike. Go back to the counts.
- **Throwing away the result.** Save it. It takes minutes to make and seconds to read.

## Exercises

1. How many untreated cells have at least one best buddy?
2. In how many percent of the pairs do both cells have `LYZ`, or neither?
3. How far apart are the centres of the cells with a value of `GNLY` above 3, a marker of NK cells, after joining?
