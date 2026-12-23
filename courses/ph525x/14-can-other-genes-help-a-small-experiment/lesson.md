# Can other genes help a small experiment?

**The question.** You have three samples in each group. That is too few to know how much a gene varies. Can the other 12,000 genes help?

**Why it matters.** Most experiments in genomics have two to five samples in each group. The tools that everybody uses, limma, edgeR and DESeq2, all rest on the idea of this lesson.

**The goal.** Follow the chapter on hierarchical models with an experiment where 16 genes were changed on purpose, so we can count the right answers.

## What you will learn

- Why a t-test with three samples picks the wrong genes.
- How to borrow information from other genes.
- What a moderated t-test is.

## Data

Six microarrays with 12,626 genes from Affymetrix's spike-in experiment. All six got the same RNA. Only 16 genes were added in different amounts to the first three and the last three. Every other difference is chance.

## Step: Test every gene.

One t-test for each gene. At an FDR of 5% it finds only 1 of the 16 genes. Among the ten smallest p-values, 4 are right and 6 are wrong.

The plot is a **volcano plot**: the difference on the x axis, the evidence on the y axis. The 16 genes are blue. Red ones have a p-value below 0.01 but were not changed. Many red genes show hardly any difference. How can they have such small p-values?

One gene, 1708_at, changed so much that it lies outside the plot, as in the course.

## Step: Look at the standard deviations.

A t value is the difference divided by its standard error. If a gene's SD comes out much too small, by luck, its t value becomes huge.

This is what happens here. The usual SD of a gene is 0.116. The SDs of the 6 wrong genes have a median of 0.027. With three samples, three values fall close together now and then. Among 12,626 genes it happens often.

## Step: Pull the variances towards a common value.

An SD of 0.027 is hard to believe when nearly all other genes have about 0.12. So we combine two sources:

- the gene's own variance, from 4 degrees of freedom
- the common variance of all genes

The data say how much weight the common value gets. Here it counts as 7.59 degrees of freedom, more than the gene's own 4. The common SD is 0.119.

The new variance is the weighted average of the two. For gene 1015_s_at it rises from 0.0018 to 0.0099. A very high one falls from 0.199 to 0.078. In the plot all lines lean towards the middle. This is called **shrinkage**.

A model like this has two levels: the genes have variances, and the variances have a distribution. That is why it is called **hierarchical**. Learning the distribution from the data is called **empirical Bayes**.

## Step: Test with the better variances.

The t-test with these variances is called the **moderated t-test**:

| | t-test | Moderated t-test |
|---|---|---|
| Found at an FDR of 5% | 1 of 16 | 6 of 16 |
| Right among the first ten | 4 | 8 |

The samples are the same. In the second volcano plot, the red genes with tiny differences have dropped below the line.

The colours still show the first test. A red gene had a p-value below 0.01 there. The course's caption says that red shows the new p-values, but its code keeps the old colours.

## Common mistakes

- **Using plain t-tests on thousands of genes with few samples.** Use a method that shares information.
- **Adding a rule for the difference instead.** People often ask for a small p-value and a large difference. It hides the problem, but gives no honest error rate.
- **Expecting wonders.** The method finds 6 of 16, not all. More samples would help more.
- **Using it for a handful of genes.** The common value must be learned from many.

## Your own data

`gene_lm_fit(values, design)` fits every gene of a matrix, and `gene_lm_test(fit, "groupb")` gives the moderated tests. The values must be on a log scale. For counts from sequencing, use `voom` first or a method for counts.

## Exercises

1. A gene has an SD of 0.03 from 3 + 3 samples. The common variance is 0.0141, with a weight of 7.59 degrees of freedom. What is the moderated SD?
2. The same SD comes from 11 + 11 samples, so from 20 degrees of freedom. What is it now?
