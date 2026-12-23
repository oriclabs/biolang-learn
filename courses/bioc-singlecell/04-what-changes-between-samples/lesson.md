# What changes between samples?

**The question.** You have six samples of mouse embryos. Three hold cells that were injected into the embryos, three the embryos' own
cells. Which genes and which types of cells differ?

**Why it matters.** This is a control experiment: injected and own cells are both normal. A study of a missing gene injects cells in the same
way, so it must first know what the injection alone changes.

**The goal.** Join six samples, see and remove what separates them for technical reasons, and then compare the two groups: first
gene by gene in one type of cell, then by the number of cells of each type.

## What you will learn

- What a batch effect looks like, and what its correction may be used for.
- Why the cells of a sample are added up before a test.
- How to test for genes that differ between two groups.
- How to test whether a type of cell became rarer.

## Data

| File | What it holds |
|---|---|
| `counts-5.rds` to `counts-10.rds` | the counts of six samples |
| `cells-5.rds` to `cells-10.rds` | what the authors know of the cells, with their types |
| `genes.rds` | the identifier and the symbol of each gene |

The samples come in pairs. Each pair is one **pool** of embryos. The injected cells carry a red marker, tomato:

| Pool | Injected cells (tomato) | The embryos' own cells |
|---|---|---|
| 3 | sample 5 | sample 6 |
| 4 | sample 7 | sample 8 |
| 5 | sample 9 | sample 10 |

## Step: Load six samples.

The doublets are left out and half of the cells of each sample are drawn, the same ones that the course draws in R. 9,712 cells remain.

The course wants to drop stripped nuclei as well, but writes `stripped` where the data say `Stripped`, so 27 of them stay. We keep them
too, to get the same numbers. In your own work, count what a filter removes.

## Step: See the samples lie apart.

The samples are normalised and mapped together. Where cells are coloured by sample, samples 5 and 6 form groups of their own. They
are pool 3, handled together and apart from the others. That is a **batch effect**: it says how the cells were handled, not what they are.

A number says the same. Of the 15 nearest neighbours of a cell, 53% come from its own sample.

## Step: Bring the samples together.

**Mutual nearest neighbours** finds pairs of cells in two samples that are each other's nearest. Such pairs are taken for the same
type, and the distance between them for the batch effect, which is then removed. After it, 24% of the neighbours come from the
same sample, and the map shows types and no longer samples.

Use the corrected values to map cells and to group them. Do **not** test genes with them: a correction may add
differences or take real ones away. All tests below use the original counts.

## Step: Add up the cells of each type in each sample.

The 239 mesenchyme cells of sample 9 are not 239 repeats of the experiment. They come from one pool of embryos and are alike for
that reason. A test that takes them for repeats finds far too many differences.

So the counts of all cells of one type in one sample are added up to a **pseudobulk** sample. Six samples give six numbers for each gene, and methods for
bulk RNA-seq fit.

## Step: Test the genes of one cell type.

Mesenchyme comes first. 9,029 genes have enough counts to be tested. Before the test, look at the samples:

- **MD plots** show each sample against the mean of the others. The points should lie around 0.
- The **MDS plot** shows which samples are alike. Injected and own cells lie on different sides from top to bottom, and pool 3 lies to
  the right. The model therefore gets both, pool and tomato.
- The **BCV plot** shows how much a gene varies between samples of the same kind.

14 genes change, 7 up and 7 down. For a control that is good news: the injection changes little. The marker `tomato-td` is one of
the 14, and it must be. If it were missing, you would suspect that samples were swapped.

`logFC` is the change on a log2 scale: 1 is twice as much, -1 half, and -4.2 about one eighteenth.

## Step: Compare two designs.

Does it matter that the model knows the pools? For Erythroid3, 18 genes change with the pools in the model and 16 without. The size of the changes is almost
the same. Here the pools matter little. If the changes were very different, you would have to find out why.

## Step: Compare the number of cells.

Now the cells of each type are counted, and a table of 30 types and 6 samples takes the place of the genes. One problem is new:
the shares of all types sum to 1. If one type vanishes, all others seem to grow. There are two ways to deal with it:

- Assume that most types do not change, and normalise by them.
- Do not normalise, but accept only changes larger than twofold.

Both find the same two: the injected cells hardly become ExE ectoderm (1 cell of 75) or parietal endoderm (none of 34). Both belong
to the tissues around the embryo, not to the embryo itself, and embryonic stem cells rarely form those. A study of a missing gene must
not blame the gene for this.

## Common mistakes

- **Testing cells instead of samples.** The p-values become tiny and mean nothing.
- **Testing genes on corrected values.**
- **Correcting when batch and treatment are the same.** If all treated samples are in one batch, nothing can tell the two apart.
- **Reading shares as numbers.** A larger share may only mean that other types are gone.

## Your own data

1. Plan three or more samples in each group, and treated and untreated in every batch.
2. Map the cells by sample, by batch and by type before any correction.
3. Add up the counts for each type and sample, and drop sums of fewer than ten cells.
4. Put the batch into the model. Leave the counts as they are.

## Exercises

1. How many genes change in Surface ectoderm cells, with the pools in the model?
2. How many of the 30 types have more injected cells than own cells in all three pools?
