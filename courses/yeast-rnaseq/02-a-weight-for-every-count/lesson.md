# A weight for every count

**The question.** Which genes differ between the mutant and the wild type, with only three samples of each?

**Why it matters.** Three samples say little about how much a gene varies. But there are 7,127 genes, and together they
say a lot. The package limma lets the genes help each other, and this is why small experiments work at all.

**The goal.** Find the genes that differ with voom and limma's moderated t-test.

## What you will learn

- Why a t-test for each gene wastes information.
- What voom's weights are.
- What a volcano plot shows.

## Data

Reads of baker's yeast (Lee and others, 2008), counted for 7,127 genes: three samples of the wild type and three of a
mutant that cannot break down RNA as it should. The lessons follow the chapter on differential expression of the
[RNA-seq data analysis workshop](https://genomicsaotearoa.github.io/RNA-seq-workshop/) by Genomics Aotearoa and the
University of Otago, and compare the numbers it prints with ours.

## Step: What if we simply did a t-test?

For one gene that works. YDL244W has 2.2 in the mutant and 1.0 in the wild type, as log2 of the reads per million, with p = 0.012.

But the test knows this gene from six numbers only. If they happen to lie close together, a tiny difference looks
certain. With thousands of genes this happens often.

## Step: What does voom look at?

Each point is a gene: how many reads it has, and how much it varies around its group's average. Genes with few reads
vary more. The red curve is the trend.

**voom** reads from the curve how reliable each single count is, and gives it a weight. After that an ordinary linear model
may be used, gene by gene.

The curve is a smooth average, and how smooth is a choice. The workshop used half of the genes at a time, and so do we here.

## Step: What does voom change?

The values themselves hardly change. Genes with many reads lie on the line. Those with few move down, because voom adds half a
read before it takes the logarithm, and the other method adds three.

## Step: Should the samples be made alike?

One can force all samples into the same shape with **quantile normalisation**. The second picture shows the result: six equal
boxes.

That assumes that the samples ought to be alike. In this mutant they are not, and the difference is what we are looking for. Neither
the workshop nor we use it further.

## Step: Which genes differ?

A linear model is fitted to each gene, with the weights. Then each gene's variance is drawn towards what is
usual for all genes. This is the **moderated t-test**.

The model compares the wild type with the mutant. So a **positive** change means more reads in the wild type.

## Step: How large must a difference be?

5,140 genes have an adjusted p-value up to 0.05: nearly three quarters of all. Such a number is unusual, and it comes from
the mutant.

A certain difference can still be small. Of these genes, 1,891 more than double or halve. The volcano plot shows both: to the sides
the size, upwards the certainty.

## Step: What would limma do today?

Today's limma chooses the width of the smooth curve by the number of genes. With that it finds 5,138 genes in place
of 5,140. BioLang does the same when no width is given.

## Step: Are these the numbers of the workshop?

The table compares them. There is no Python program here, because voom and limma exist in R only.

## Exercises

1. Of the genes that differ, how many are higher in the mutant?
2. How many genes differ by more than a doubling when the test itself asks for that?
3. How many genes would a t-test for each gene find, with the same adjustment?

## Common mistakes

- **Reading the sign the wrong way.** Look at the counts of one gene to see which group is higher.
- **Sorting by fold change only.** The largest changes are often in genes with hardly any reads.
- **Cutting at a doubling afterwards.** Exercise 2 shows the stricter way: ask for it in the test.
