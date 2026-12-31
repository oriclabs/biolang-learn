# Do samples agree?

**The question.** Are the two test samples alike, are the two controls, and do the groups differ?

**Why it matters.** If two samples of the same group differ as much as the groups do, no test can help. This is seen in minutes, before any test.

**The goal.** Compare 963 sites that all four samples share.

## What you will learn

- How to bring samples to the same sites.
- What correlation, a tree and principal components each show.
- How to ask whether the laboratory, and not biology, separates samples.

## Data

The four files of the first lesson.

The files belong to [methylKit](https://bioconductor.org/packages/release/bioc/vignettes/methylKit/inst/doc/methylKit.html), a package of Bioconductor, and hold a small part of human chromosome 21 (genome version hg18). The lesson follows a part of its guide and compares the numbers it prints with ours.

## Step: Which sites do all samples share?

Only 963 sites have 10 reads or more in all four samples, of about 2,000 in each. The rest cannot be compared fairly. A site needs the same place and the same strand.

## Step: How alike are the samples?

The two controls agree best (r = 0.947), then the two test samples (0.925). Between the groups it is about 0.88. So samples of a group are more alike than samples of different groups.

All four values are high. Most sites are near 0 or near 100 in every sample, and that alone gives a high correlation.

## Step: Which samples belong together?

A tree joins the most similar samples first. The controls come first, then the test samples, and the two pairs meet last and much higher up.

## Step: What separates them?

The first principal component holds 92 percent of the differences between sites. It has about the same weight for all samples: it says which sites are methylated everywhere, and nothing about the groups.

The second one holds 4.5 percent and separates test from control. This is the one we care about.

The third, 1.9 percent, separates the two test samples from each other. The sign of a component has no meaning, so BioLang and R may show it mirrored.

## Step: Could a batch be behind it?

Suppose test samples were handled on one day and controls on another. Then group and day cannot be told apart, whatever we compute.

The guide invents a batch and an age for each sample to show the check. The smallest p-value for the batch is 0.33. This does not clear the batch: with two samples against two, 0.33 is the smallest value the test can give.

## Exercises

1. How many sites do test1 and test2 share?
2. At how many of the 963 sites do all four samples have only methylated reads?
3. What is the rank correlation of test1 and test2?

## Common mistakes

- Taking a correlation of 0.88 for good agreement without a look at the picture.
- Reading the first component as the difference between groups. Look at its weights.
- Testing for a batch with four samples and believing the result.
