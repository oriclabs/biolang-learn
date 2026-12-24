# Genes that differ: cells or donors?

**The question.** Which genes does interferon switch on in monocytes?

**Why it matters.** Eight donors gave 14,000 cells. Cells of one donor resemble each other, so they are not 14,000 independent answers. A test that treats them so finds too much.

**The goal.** You compare types of cells, then treated with untreated cells in two ways, by cells and by donors, and see where the two disagree.

## What you will learn

- How to find the genes that set one type of cell apart.
- What a pseudobulk is, and why it fits questions about people.
- What p-values from single cells do and do not say.
- How a plot by donor tells which result to believe.

## Data

Blood cells of eight patients, half of each sample treated with interferon beta (Kang and others, 2018). A second pair of files says which donor each cell comes from. That was read from their genetic differences.

## Step: Load the cells of two conditions.

6,548 cells are untreated (`CTRL`) and 7,451 treated (`STIM`). Their types are already named.

## Step: Compare two types of cells.

The usual test is Wilcoxon's rank sum test. The table gives, for each gene:

- `avg_log2FC`: the change on a log2 scale. 1 means twice as much.
- `pct.1` and `pct.2`: the share of cells with the gene in the first and the second group.
- `p_val_adj`: the p-value times the number of genes (Bonferroni).

`FCGR3A` comes out near the top for CD16 monocytes, as it should: it is the gene of CD16. For a question about types of cells, this test is fine.

## Step: Say which donor each cell comes from.

Some barcodes occur in both samples or hold two cells. Those are left out, and 13,668 cells remain. The donors are not equally represented: `donors.csv` shows how many cells each gave.

## Step: Add up the cells of each donor and test the donors.

All CD14 monocytes of one donor and one condition are added up into one column of counts, a **pseudobulk**. There are now 8 treated against 8 untreated samples. DESeq2 was made for such tables and tests each gene.

The top genes, such as `IL1RN` and `ISG20`, are known to react to interferon.

## Step: Test the cells instead and compare.

The Wilcoxon test with every cell gives a p-value of 0 for hundreds of genes: smaller than a computer can write. Counting genes with p below 0.05:

- 3,518 genes are found by both,
- 1,639 only when cells are tested,
- 227 only when donors are tested.

## Step: Look at genes on which both agree, and at two on which they don't.

Both tests agree on `IL1RN` and `IFITM2`:

![Treated and untreated cells](figures/agree.png)

Every donor shows the change:

![The same by donor](figures/agree-by-donor.png)

For `SRGN` and `HLA-DRA`, only the test of cells calls a difference (p about 1e-19 and 1e-8). By donor it is not significant (0.18 and 0.19):

![Treated and untreated cells](figures/disagree.png)

![The same by donor](figures/disagree-by-donor.png)

Look at the size. `SRGN` falls in all eight donors, but only by 0.1 to 0.4 on the log scale. With thousands of cells, even such a small shift reaches a tiny p-value. For the test of donors it is no more than two samples usually differ by.

So "not significant" does not mean "no change". This test does not know that a treated and an untreated sample come from the same person. A test that pairs them would be sharper. But a change this small deserves caution either way.

## Common mistakes

- **Taking cells for people.** For a treatment, a disease or an age, the number of donors counts.
- **Ranking by p-value alone.** Look at the size of the change and at the shares as well.
- **Averages in place of sums.** DESeq2 needs whole counts, so add the cells up.

## Exercises

1. How many genes have an adjusted p-value below 0.05 between CD16 and CD14 monocytes?
2. Which donor gave the most cells, and how many?
3. Test B cells of treated and untreated donors in the same way. How many genes have an adjusted p-value below 0.05?
