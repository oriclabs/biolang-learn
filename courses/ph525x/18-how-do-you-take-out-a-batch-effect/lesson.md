# How do you take out a batch effect?

**The question.** Your samples were measured on different days, and the days left their mark. How do you still find the real differences?

**Why it matters.** Almost every large data set has batches. Ignore them and you publish wrong genes. Remove them carelessly and you throw away the real ones.

**The goal.** Follow the chapters on adjusting with linear models and with factor analysis. Compare men with women, where we know what to expect: true differences lie on the sex chromosomes.

## What you will learn

- How to check a method with genes whose answer you know.
- How to put a known batch into the model.
- What ComBat does.
- How surrogate variables find batches that nobody wrote down.

## Data

8,793 genes of 24 people: 12 women and 12 men, measured in June and in October 2005.

## Step: Look at the genes, the sexes and the months.

The groups are mixed up with the months, but not completely:

| | June | October |
|---|---|---|
| Women | 3 | 9 |
| Men | 9 | 3 |

The picture shows 116 genes, one row each, in blue for low and red for high. The women are the first 12 columns. Near the top, the genes of chromosome Y are blue in women and red in men. At the bottom, 46 genes follow the month.

## Step: Test every gene as if nothing were wrong.

The genes on the other chromosomes, the **autosomal** genes, should hardly differ between men and women. So their p-values should be spread evenly, and 5% of them should lie below 0.05.

They are not even: 15.5% lie below 0.05. The test calls 59 genes with a q-value below 0.1. Only 20 of them lie on X or Y.

## Step: Put the month into the model.

A linear model can hold both the sex and the month. For gene 7635 the difference between the sexes was −0.66 with a p-value of 0.04. With the month in the model it is −0.04 with a p-value of 0.87. The difference came from the month.

Now 17 genes are called, and 15 of them lie on X or Y. 6.2% of the autosomal p-values lie below 0.05. A great improvement.

The signs in this volcano plot are turned around: the model gives women less men, the t-test men less women. The course does the same.

## Step: Take the month out with ComBat.

**ComBat** corrects the values themselves. For each gene it estimates the shift and the spread of each batch, pulls these estimates towards those of the other genes, and takes them out. We tell it to keep the effect of the sex.

A t-test on the corrected values calls 68 genes, and 12.5% of the autosomal p-values lie below 0.05. That is hardly better than no correction. The reason: the t-test does not know that the month was estimated and removed. It believes that it has more information than there is. If you can, put the batch into the model instead.

## Step: Look for what else differs.

Is the month really the batch? There are five days, two or three in each month. The first principal component falls from day to day, also within a month. Here the day fits better than the month.

## Step: Take the first components out.

If the first components show the batches, why not just remove them? We remove four, as the course's code does (its text says six, and a comment says two).

Now no gene is called at all, not even on chromosome Y. Only 1.8% of the autosomal p-values lie below 0.05, too few. The sex was part of these components, and we threw it out with the batches.

## Step: Estimate the hidden variables beside the sex.

**Surrogate variable analysis**, SVA, looks for hidden variables but protects the sex. It goes in rounds:

1. Give each gene a weight: high if it follows the hidden variables and not the sex.
2. Compute the components again with these weights.
3. Repeat.

The figure shows two rounds: the data times the weights, the weights, and the first hidden variable. In the second round the genes of chromosome Y that differ most have disappeared.

SVA finds 5 hidden variables here. We put them into the model beside the sex:

| Method | Genes called | On Y | On X | Autosomal p-values below 0.05 |
|---|---|---|---|---|
| t-test | 59 | 8 | 12 | 15.5% |
| Month in the model | 17 | 6 | 9 | 6.2% |
| ComBat, then t-test | 68 | 8 | 16 | 12.5% |
| Without four components | 0 | 0 | 0 | 1.8% |
| SVA | 13 | 5 | 7 | 5.8% |

With SVA, 12 of 13 genes lie on X or Y, and the p-values are nearly even. Nobody had to tell it about the dates.

The course computes the p-values after SVA with a shortcut. It leaves out that the hidden variables and the sex are related, and gets 14 genes and 6.7%. We show its result, and in the table above the exact one.

The last figure splits the data into three parts: the sex, the hidden variables, and what is left.

## Common mistakes

- **Removing components without looking.** They may hold what you are looking for.
- **Correcting the values and then testing as if nothing had happened.** The p-values become too small.
- **Forgetting to protect the groups.** ComBat and SVA must know what to keep.
- **Trying to repair a design where each group has its own batch.** No method can.

## Your own data

If you know the batch, use `model_matrix(t, "~ group + batch")`. If you don't, `sva(values, design)` finds the hidden variables, for values on a log scale; `svaseq` does it for counts. Use `combat` for pictures and clustering, where you need corrected values.

Then check the histogram of the p-values. It should be flat, with a peak on the left if there are real differences.

## Exercises

1. Run ComBat without telling it that the sex must stay. How many genes does the t-test call now, and how many of them lie on chromosome Y?
2. Remove only the first component instead of four. How many genes are called, and how many of them lie on chromosome Y?
