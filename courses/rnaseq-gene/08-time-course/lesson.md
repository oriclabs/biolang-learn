# Which genes answer stress differently without atf21?

**The question.** Fission yeast meets oxidative stress by switching many genes on and then off
again within an hour. atf21 is a transcription factor of that response. Without it, which genes
follow a different course over time?

**Why it matters.** In a time course most genes that matter change in both strains; the
interesting ones change differently. A test of each time point alone would ask the question six
times and miss genes whose difference is spread over several. A likelihood ratio test asks it
once, for all time points together.

**The goal.** The genes whose change over time differs between the strains, from one test of
the interaction terms; the counts of the top gene over time; one time point tested alone; and
the fold changes of the top 20 genes, clustered.

## What you will learn

- Write a design with an interaction, `~ strain + minute + strain:minute`, and read its
  coefficients.
- Test several coefficients at once with a likelihood ratio test against a reduced design.
- Test one coefficient of an interaction with a Wald test.
- Plot counts over time with a line through each group's means.
- Cluster genes by their fold changes in a heatmap that keeps the columns in order.

## Data

The fission data package: counts of 7,039 genes in 36 samples of *Schizosaccharomyces pombe*,
wild type and an *atf21* deletion, at 0, 15, 30, 60, 120 and 180 minutes after oxidative
stress, three replicates each (Leong and others 2014).

## Step: Load the time course.

The counts come with each sample's strain and minute. The minutes are categories, not numbers:
the design gives each time point its own coefficient, so no shape of the curve is assumed. They
are kept in time order with 0 first, the reference, as the package's factor has them.

## Step: Test for a strain-specific change over time.

The design `~ strain + minute + strain:minute` has twelve coefficients: the intercept, the
strain difference at time 0, five changes from time 0 in the wild type, and five interaction
terms, each how much more the mutant changed by that time point. The likelihood ratio test fits
the model again without the interaction terms, `~ strain + minute`, and asks whether the full
model fits a gene's counts better than chance would explain.

Fifteen genes have an adjusted p-value below 0.1. The first is *atf21* itself (SPBC2F12.09c),
which the mutant lacks, then *urg3*, *urg1* and *urg2*. A gene that rises and falls the same way
in both strains is not among them: the test removed only the strain-specific part.

## Step: Plot the counts of the top gene over time.

The counts of *atf21* climb about 300 times in the wild type by minute 30 and fall back by
minute 60. In the mutant they follow a similar rise, from a gene that was cut short, then stay
higher at 60 and 120 minutes. The lines join the geometric means of each strain's three samples:
on a log scale ggplot averages the logarithms.

## Step: Test one time point.

The coefficient `strainmut:minute30` is the mutant's extra change by minute 30. Its Wald test
finds no gene with an adjusted p-value below 0.1; the smallest is *atf21*'s, 0.28, with a fold
change of -2.6. One time point alone, with three samples a side, shows less than all five
together.

## Step: Take every gene's log2 fold changes.

The fitted coefficients are the model's log2 fold changes, the maximum likelihood estimates
without shrinkage. They are named here as DESeq2 names them: `minute_30_vs_0` for the wild
type's change, `strainmut.minute30` for the mutant's extra change.

## Step: Cluster the genes by their profiles.

For the 20 genes with the smallest adjusted p-values, the five changes over time and the five
interaction terms, cut at -3 and 3 so a few large values do not wash out the colours. The rows
are clustered; the columns stay in time order. The bottom group (*atf21*, *urg1* and *urg2*
among them) rises strongly in the wild type from 15 to 60 minutes, the red cells on the left,
and changes differently in the mutant, the cells on the right.

## Exercises

1. The lesson's test misses genes that change over time the same way in both strains. Test
   instead against `~ strain`, leaving out every term with minute: how many genes change over
   time in either strain, with an adjusted p-value below 0.1?
2. Test the strain difference at time 0, the coefficient `strainmut`. How many genes differ, and
   which has the smallest adjusted p-value?
