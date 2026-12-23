# Which genes change together?

**The question.** So far each test compared one group with the control. There are three groups.
Which genes differ between any of them, and which of those genes behave alike?

**Why it matters.** Genes that go up and down together are often switched by the same thing.
A list of thousands of changed genes says little; four groups with a clear shape are
something to follow up.

**The goal.** One list of the genes that differ between any of the three groups, the 1000
surest of them sorted by the shape of their change, and a plot of each shape.

## What you will learn

- Test several groups at once with a likelihood ratio test, and when to use it.
- Sort genes into groups with a clustering tree.
- Look inside a cluster before believing its picture.

## Data

The counts of the first lesson: each row a gene, each column a sample, each number the
reads counted for that gene.

| Group | Samples | Meaning |
|---|---|---|
| control | IR.1, IR.2, IR.3 | treated with an irrelevant siRNA |
| knockdown | KD.2, KD.3 | makes less MOV10 |
| overexpression | OE.1, OE.2, OE.3 | makes more MOV10 |

## Step: Test all three groups at once.

The **likelihood ratio test** fits each gene twice: once with a mean for each group, and once
with a single mean for all samples. If the first explains the counts much better, the groups
matter. 9,511 genes pass at an adjusted p-value below 0.05.

There is no single fold change here, because three groups have more than one difference.
DESeq2 prints one in this table all the same: it belongs to one pair of groups, not to the test.

## Step: Compare with the two pairwise tests.

6,286 of the 6,512 genes of the overexpression are in the new list, and 4,790 of the 4,909 of the
knockdown. The overlap is large but not complete, as the tests ask different questions. A gene
that differs only between the knockdown and the overexpression is found by this test and by
neither of the others.

## Step: Take the levels of the 1000 surest genes.

The counts are put on a log2 scale with `rlog`, which steadies the small ones, and each gene
gets the mean of each group. The course takes 1000 genes to save time; so do we, to compare.

## Step: Group the genes by the shape of their change.

This is what the course's `degPatterns` does, step by step:

1. Two genes are compared by **Kendall's rank correlation** of their group means. It looks only
   at the order of the means: which group is lowest, which highest.
2. A tree is built by dividing: all genes start together, and the widest group is split in two
   until each gene is alone. This method is called DIANA.
3. The tree is cut at a height taken from the tree itself, its **divisive coefficient**.

Three means can only be in six orders, so there are only six kinds of gene here, whatever the
number of genes. The cut gives four groups. Groups 3 and 4 have one order each. Groups 1 and 2
have two each: in group 1 the overexpression is always highest, but 205 genes go down in the
knockdown and 137 go up.

## Step: Plot each group.

Each gene is a thin line, as its distance from its own mean. The thick line joins the means of
the group. `degPatterns` draws a smooth curve through the same three points; we join them with
straight lines, since there is nothing to measure between a knockdown and an overexpression.

In group 1 the lines between the control and the knockdown cross. That is the picture of two
kinds of gene in one group. If you want the genes that follow MOV10, down when there is less of it
and up when there is more, take the 205 with that order and not the whole group.

## Step: Save the results.

The test of every gene, and the 1000 genes with their means and group, for the lessons on what
the genes do.

## Common mistakes

- **Reading the fold change beside a likelihood ratio test as its result.** It belongs to one
  pair of groups.
- **Taking each cluster for one behaviour.** The method decides where to cut. Print what is in a
  cluster before naming it.
- **Clustering genes that do not change.** Noise has a shape too, and will get a cluster.

## Your own data

1. Use the likelihood ratio test for three groups or more, and for a series of time points.
2. With a treatment over time, ask whether the treatment changes the course of time. The full
   model has the interaction and the reduced one does not:
   `nb_fit(counts, model_matrix(samples, "~ treatment + time + treatment:time"))`, then
   `nb_test(fit, {reduced: model_matrix(samples, "~ treatment + time")})`. A gene that rises
   the same way with and without the treatment is then not found; one that rises only with it is.
3. With many time points the ranks say much more than with three groups, and the clusters mean more.

## Exercises

1. How many genes are in the list of the likelihood ratio test and in neither of the two
   pairwise lists?
2. Cut the tree into six groups instead. How large are they, and how many orders of the means
   does each one have?
