# Which sites differ?

**The question.** At which sites do test samples and controls differ, and how sure can we be?

**Why it matters.** Many sites with many reads give very small p-values. Whether these can be believed depends on something the simple test does not ask: do the samples of one group agree with each other?

**The goal.** Test 963 sites, choose those that differ, and check the choice with the replicates.

## What you will learn

- How a likelihood ratio compares two models.
- Why a study asks for a minimal difference as well as a small p-value.
- What overdispersion is, and what it does to p-values.
- How to test windows instead of single sites.

## Data

The four files of the first lesson.

The files belong to [methylKit](https://bioconductor.org/packages/release/bioc/vignettes/methylKit/inst/doc/methylKit.html), a package of Bioconductor, and hold a small part of human chromosome 21 (genome version hg18). The lesson follows a part of its guide and compares the numbers it prints with ours.

## Step: Test one site

Take the fifth site. In the test samples 156 of 179 reads are methylated, in the controls 41 of 60. We compare two models: one share for all samples, or one for each group. The second always fits better, and the question is by how much.

The gain in likelihood gives a p-value of 0.0016. A logistic regression gives the same, and it can also take in age or sex.

## Step: Test all sites

The rule of the guide asks for a q-value below 0.01 and a difference of at least 25 percentage points. With thousands of reads even a difference of 1 point gives a tiny p-value, but hardly matters.

A **q-value** corrects for the number of tests. The guide first estimates the share of sites that do not differ (59 percent), and multiplies the usual adjusted p-values by it. We take this share from the guide. Then 75 sites are more methylated in the test samples and 59 less, as printed there. Without the share it is 73 and 57.

## Step: Do the replicates agree?

This step is ours.

The test assumes that the two samples of a group differ only by the chance of drawing reads. We can measure this: the **scatter** is about 1 if it is true. Chance alone would put it above 4 at 2 percent of the sites. Here it is above 4 at 20 percent (191 of 963).

So people differ more than reads do, which is called **overdispersion**. The guide offers a correction for it. If we apply it site by site, the number with p below 0.01 falls from 262 to 0.

Both are extreme. Without the correction we claim too much. With it, two samples in each group are too few to find anything. The remedy is more samples, not more reads. Methods that share information between sites help as well.

## Step: Look at windows instead of sites

Neighbouring sites tend to change together. We add up the reads in windows of 1,000 letters and keep those with at least 10 sites. Then there are fewer tests, and each has more reads.

27 windows are found in all four samples, and 17 of them have p below 0.01. The same warning holds here.

## Exercises

1. How many sites pass the strict rule of Bonferroni: p below 0.05 divided by the number of tests?
2. How many sites have a q-value below 0.05, whatever the difference?
3. What is the mean difference over all sites?

## Common mistakes

- Counting reads as if each came from another person.
- Reporting sites by p-value alone.
- Choosing the correction by which one gives the nicer list.
