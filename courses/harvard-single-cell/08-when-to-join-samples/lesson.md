# When to join samples

**The question.** Your treated and untreated cells lie in different places. Is that the treatment, or do the same types of cells no longer find each other?

**Why it matters.** You want to compare treated monocytes with untreated monocytes. For that, both must land in the same group. If each sample makes its own groups, there is nothing to compare.

**The goal.** Follow the eighth lesson of Harvard's single-cell course: decide whether the samples need joining, called **integration**, and understand how Seurat does it. The next lesson does it for all cells.

## What you will learn

- When to join samples, and when not to.
- How a marker gene shows that the same cells lie apart.
- What anchors are, and how they bring two samples together.

## Data

| Folder | What it holds |
|---|---|
| `ctrl_raw_feature_bc_matrix` | untreated cells |
| `stim_raw_feature_bc_matrix` | cells treated with interferon beta |

The program begins by keeping the good cells and genes, exactly as in lesson 5.

## Join or not?

Not every study needs it. **Look at the cells without it first.** Reasons to join are differences that hide what you study:

- **Conditions.** Treated and untreated, as here.
- **Batches.** The same work on different days.
- **Methods.** Two studies of the same tissue, made with different kits.

If cells of the same type already lie together, leave them as they are.

## Step: Draw the samples.

These are the principal components of lesson 7.

![Cells by sample](figures/pca_sample.png)

The two colours hardly mix. But that alone does not tell you why. Perhaps the samples hold different cells?

## Step: Follow one gene.

`LYZ` is a marker of monocytes. Treated or not, a monocyte is a monocyte, so all of them should lie in one place.

![Cells by the activity of LYZ](figures/pca_lyz.png)

They lie in two. About 3,500 cells in each sample have `LYZ`, so both samples hold the same kind of cell. Yet in the table, their centres are about 17 units apart. **So the samples need joining.**

## How Seurat joins samples

1. **Choose genes** that vary in both samples.
2. **Find what the samples share.** Canonical correlation analysis (CCA) is like principal component analysis, but it looks for directions that both samples have in common.
3. **Find best buddies.** A cell looks for its nearest cell in the other sample. If that cell chooses it in return, the two are an **anchor**.
4. **Drop bad anchors.** If the neighbours of one cell are no buddies of the neighbours of the other, the pair was chance.
5. **Correct.** Each anchor says how far the samples are apart at that place. Every cell is moved by the anchors near it.

Let us do steps 3 and 5 by hand.

## Step: Find best buddies.

Here are thirteen made-up cells with two values each: T cells and monocytes in both samples, and a platelet, `c7`, only in the untreated one.

For each untreated cell, we look for the nearest treated cell, and then back again. Two pairs choose each other: `c3` with `s1`, both T cells, and `c5` with `s6`, both monocytes. The program never looked at the types.

The platelet found a nearest cell too, but it was not chosen in return. So it has no anchor. That is what you want: **a type that only one sample has stays on its own**.

## Step: Move the treated cells.

Each treated cell follows the anchor nearest to it. `s1` lands exactly on its buddy, and the others come along. The T cells and the monocytes are moved by different amounts, because each type has its own anchor.

Seurat does the same with thousands of anchors. It takes an average of many, and those that are near and good count for more.

## The way of the course's Python code

The course uses **scVI** in Python. It is a neural network with a narrow middle. One half squeezes the counts of a cell into a few numbers, and the other half tries to rebuild the counts from them. The second half is told which sample the cell is
from, so the numbers in the middle don't have to hold that. These numbers then serve like principal components.

## Common mistakes

- **Always joining.** You may wipe out a real difference. Look first.
- **Expecting everything to overlap.** A cell type of one sample alone should stay alone.
- **Testing genes on the corrected values.** Use them to group the cells. To compare genes, go back to the counts.

## Exercises

1. How far apart are the centres of the cells with `LYZ` in the two samples?
2. Which treated cell is nearest to the platelet `c7`?
3. Move `c7` by 5 to the right and 7 up. How many pairs of best buddies are there now? Look at which of them is wrong.
