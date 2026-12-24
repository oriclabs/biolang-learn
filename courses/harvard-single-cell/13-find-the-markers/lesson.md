# Find the markers

**The question.** Which genes set each group of cells apart from the others?

**Why it matters.** In lesson 11 you looked for genes you already knew. That works for well-studied cells only. Here the data itself tells you which genes to look at, and you use them to give every group a name.

**The goal.** Follow the thirteenth lesson of Harvard's single-cell course: find the marker genes of every group, find those that hold in both samples, compare groups that look alike, and name the cells.

## What you will learn

- How to test every gene in every group, and how to read the result.
- Why the p-values here are for sorting, not for proving.
- How to find markers that don't depend on the sample.
- How to compare one group with its closest neighbours only.
- How to turn numbers into names of cell types.

## Data

| File | What it holds |
|---|---|
| `seurat_integrated.rds` | the course's own 29,629 grouped cells, as in lessons 11 and 12 |
| `annotation.csv` | a description of each gene, from Ensembl |

You need about 8 GB of free memory.

## Step: Compare each group with all other cells.

![The groups](figures/groups.png)

The Wilcoxon test takes one gene, puts all cells in the order of their value, and asks whether the cells of the group stand higher than the rest. It does that for every gene in every group. Three numbers describe each marker:

- **avg_log2fc**: how much higher the gene is in the group. 1 means twice as high, 2 means four times.
- **pct_1** and **pct_2**: the share of cells that show the gene, in the group and in all others.

A good marker has a high `avg_log2fc` and a large gap between `pct_1` and `pct_2`.

Genes of the ribosome (`RPL…`, `RPS…`) are left out, as they say little about the type of a cell.

**Mind the p-values.** The groups were made from the same genes that are now tested, and every cell counts as a sample of its own. The p-values are therefore far too small. Use them to sort the genes, not as proof.

## Step: Add what each gene is.

A name such as `LTB` tells you little. The annotation adds "lymphotoxin beta". The first genes of group 1 are `CCR7` and `SELL`, which are known from naive T cells.

## Step: Find markers that hold in both samples.

A gene can look like a marker only because of the treatment. So the test is done twice, once in the untreated and once in the treated cells, and only genes found in both are kept. They are sorted by the smaller of the two p-values, corrected for having picked the smaller one.

Groups 1, 3, 6 and 8 were T cells by their known genes. The table shows ten markers of each.

## Step: Look at the states of the T cells.

The markers of these four groups belong to known states:

| State | Genes |
|---|---|
| Naive T cells | `CCR7`, `SELL` |
| Activated T cells | `CREM`, `CD69` |
| Heat shock | `HSPH1`, `HSPE1` |
| DNA damage repair | `DNAJB1` |

![Genes of the T cell states](figures/t_cells.png)

Group 1 is naive. Group 6 shows heat shock and damage genes, which are signs of stressed or dying cells. Group 3 is highest in `CREM`.

## Step: Compare one group with its neighbours.

Against *all* other cells, groups 1 and 3 get many of the same markers, because both are T cells. To see what separates them, compare group 3 with groups 1, 6 and 8 only.

`CREM` is higher in group 3, `CCR7` and `SELL` are lower. This fits activated T cells.

## Step: Name the groups.

![The cells with their names](figures/named.png)

Groups 2 and 4 get one name, and so do 7, 11 and 14, and 9 and 12. The names are a proposal. The stressed cells tell you little about biology, so the course takes them out:

![Without the stressed cells](figures/without_stressed.png)

## Step: Compare the samples.

![Cells of each type](figures/cells_per_type.png)

The two samples hold much the same number of each type. Whether a difference is real can't be tested here: there is one sample of each kind, and you would need several.

Within one type you can ask which genes the treatment changes. These are the B cells:

![Genes that differ between the samples in B cells](figures/volcano.png)

Genes on the left are higher in the treated cells. Many begin with `IFI`, which stands for interferon-induced: the treatment was interferon beta, so this is what you would hope to see.

## Common mistakes

- **Reporting these p-values as a result.** Thousands of cells are not thousands of samples. To compare conditions, add up the cells of each person and test the persons.
- **Trusting one marker.** Look for several genes that point to the same type.
- **Naming a poor group.** Ask first whether the cells are stressed.

## Exercises

1. Find the markers of group 10 that hold in both samples, with a change of at least 0.25. At which places are `FCGR3A` and `MS4A7`?
2. Groups 2 and 4 are both CD14+ monocytes. Which five genes come first among those higher in group 4 than in group 2?
3. Groups 9 and 12 are both NK cells. Which five genes come first among those higher in group 12 than in group 9?
