# Normalize, and look for unwanted variation

**The question.** You have 29,629 good cells. What makes them differ: their biology, or something you don't care about?

**Why it matters.** Cells are grouped later by how much they differ. If they differ because one was read more deeply, or because it was dividing, you group them by that, and not by
their type.

**The goal.** Follow the seventh lesson of Harvard's single-cell course: normalize the counts, find the genes that vary, draw the cells on their principal components, and decide what has to be
removed.

## What you will learn

- Why counts are normalized, and how the simple way works.
- How to look for unwanted variation in a figure.
- How to give each cell a phase of the cell cycle.
- What SCTransform does differently.

## Data

| File | What it holds |
|---|---|
| `ctrl_raw_feature_bc_matrix` | untreated cells |
| `stim_raw_feature_bc_matrix` | cells treated with interferon beta |
| `cycle.rda` | genes that are active when a human cell divides |

The program begins by keeping the good cells and genes, exactly as in lesson 5.

## Step: Normalize the counts.

One cell may have 1,000 molecules and the next 4,000, only because more of its RNA was caught. So their counts can't be compared directly. The simple way has two parts:

1. **Scale.** Divide each count by the cell's total, and multiply by 10,000. Now all cells have the same total.
2. **Transform.** Take the logarithm of one plus the result, so that a few very active genes don't outweigh all the others.

A long gene does not get more counts here, because only one end of each molecule is read. With methods that read whole molecules, you would have to correct for length too.

## Step: Find the most variable genes.

Most genes are about the same in all cells and don't help to tell them apart. We keep the 2,000 that vary the most.

Active genes vary more simply because they have larger counts. So each gene is compared with others of a similar mean. That gives the *standardized variance* on the vertical axis.

![The variable genes, in red](figures/variable_genes.png)

The top genes make sense. `HBB`, `HBA1` and `HBA2` are the haemoglobin genes of red blood cells, and `IGKC` belongs to the antibodies of B cells. `CXCL10` and several `CCL` genes are signals of the immune system.

## Step: Run the principal component analysis.

Each gene is first scaled to a mean of 0 and a variance of 1, so that every gene has the same weight. Then 50 components are worked out, as lesson 6 did by hand for
two genes.

![Cells by sample](figures/pca_sample.png)

The two samples part along the second component. The same types of cells are in both, so they should lie on top of each other. The later lessons bring them together.

## Step: Score the cell cycle.

A cell that is dividing switches on many genes, whatever its type. Two lists of genes give each cell two scores: one for making DNA (**S**), one for getting ready to divide (**G2M**). A
cell with neither above zero is in **G1**.

![Cells by phase](figures/pca_phase.png)

It is easier to see with a panel for each phase:

![Cells by phase, side by side](figures/pca_phase_split.png)

All three phases have the same shape. The cell cycle is not what drives these components, so we leave it alone.

About a third of the cells is in each phase. That is **not** a sign that a third of blood cells are dividing, for they rarely do. The scores only say which list is a little higher, so a cell at rest gets a phase as well.

## Step: Group the cells by their mitochondrial share.

We cut the shares at their quartiles, which gives four groups of about the same size. The course asks you to draw them the same way:

![Cells by mitochondrial share](figures/pca_mito.png)

![Cells by mitochondrial share, side by side](figures/pca_mito_split.png)

This time the panels differ. Cells with a *High* share sit mostly in the lobe on the right, and few are in the two on the left. So the course removes the effect of the
mitochondrial share in the next step.

**Think before you do so.** If one type of cell simply has more mitochondria, you remove a real difference along with the unwanted one.

## Step: Transform each sample.

The simple way treats all genes alike, but it works less well for very active genes. **SCTransform** fits a model to every gene: how many molecules do you expect in a cell of this depth? What is left over, divided by its usual spread, is
the new value. A gene that is seen more often than expected in a few cells then stands out.

It is run on each sample alone, because the next lessons join the samples. The effect of the mitochondrial share is removed at the same time. It keeps 3,000 variable genes for each sample, and 2,457 of them are the same in both.

## Common mistakes

- **Removing everything you can measure.** Look first. Remove only what drives the cells apart and is not what you study.
- **Reading a phase as proof of division.** Look at the scores, not only at the name.
- **Running SCTransform on joined samples.** Its model should see one sample at a time.

## Exercises

1. The lobe on the right has a first component above 0. What share of the *Low* cells and of the *High* cells lies there?
2. How many of the ten most variable genes of SCTransform are the same in both samples?
3. How many of the cell cycle genes are among the 2,000 variable genes?
