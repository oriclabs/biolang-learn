# Can we find a batch effect nobody wrote down?

**The question.** The airway samples come from four cell lines, and the design has said so from
the start. Had nobody recorded the cell lines, could the counts themselves have shown that the
samples fall into groups, and which?

**Why it matters.** Samples prepared on different days, by different people or in different
batches of reagent differ in ways that touch many genes at once. When that is not written down,
it is left in the noise, and the tests find fewer changes than they could, or wrong ones when
the batches line up with the treatment. Methods that find such hidden groupings let the design
account for them.

**The goal.** Two surrogate variables from sva's svaseq and two factors of unwanted variation
from RUVSeq's RUVg, each a number per sample, found with only the treatment known; drawn over
the cell lines to see whether they found them, and added to the design.

## What you will learn

- What surrogate variables and factors of unwanted variation are, and how they are found.
- Find them with svaseq from normalized counts, a full design and a null design.
- Find them with RUVg from control genes, genes the treatment does not seem to change.
- Draw a value per sample over a grouping as strip charts, one above the other.
- Add the found variables to the design of the model.

## Data

The airway experiment summarized to genes, fitted and tested with the design `~ cell + dex` as
in the earlier lessons. The cell lines are used only to draw the plots: the methods are not
told them.

## Step: Using SVA with DESeq2.

svaseq works on the logarithms of normalized counts, here those of the 16,637 genes whose mean
count is above 1. It is given two designs: the full one, `~ dex`, holds what the experiment is
about; the null one, `~ 1`, the intercept alone. Whatever patterns across samples are left in
the genes once the full design is taken out are candidates for hidden variables.

It begins with the largest such pattern, as a principal component of what the design leaves.
Then, five times over, it weighs each gene by how likely it is to follow the surrogate variables
but not the treatment, from local false discovery rates of two F tests, and finds the pattern
again from the weighted genes (Leek and Storey 2007). The result is a number for each sample,
for each of the two surrogate variables asked for. A surrogate variable's sign means nothing, so
each is turned so that the first sample's value is positive.

## Step: Plot the surrogate variables over the cell lines.

The first surrogate variable sets the two samples of N061011 apart from the rest: they lie near
-0.6, all others between 0.13 and 0.26. The second sets N080611 apart, below -0.5, from N61311
and N052611 above 0.19. Without being told, svaseq has found two of the cell lines.

## Step: Add the surrogate variables to the design.

Each sample's two values become columns of the sample table, and the design takes them in
before dex: `~ sv1 + sv2 + dex`. A fit with it would test dex with the surrogate variables held
fixed, as `~ cell + dex` holds the cell lines fixed.

## Step: Using RUV with DESeq2.

RUVg starts from control genes: genes known not to change with the treatment. There is no such
list here, so the genes whose p-value in the test of dex is above 0.1 serve, 10,504 of them.
The counts of the genes with more than 5 in at least two samples are first scaled by each
sample's upper quartile, as EDASeq's betweenLaneNormalization does. Then whatever varies across
samples in the control genes' log counts can only be unwanted, and its first two patterns, as
singular vectors, are the two factors of unwanted variation (Risso and others 2014).

## Step: Plot the factors over the cell lines.

The first factor sets N080611 apart, near -0.6; the second N061011, near -0.5. They are the same
two cell lines svaseq found, in the other order.

## Step: Add the factors to the design.

As with the surrogate variables, the design becomes `~ w1 + w2 + dex`.

## Exercises

1. Fit the model with the surrogate variables in place of the cell lines, `~ sv1 + sv2 + dex`,
   and test dex. How many genes have an adjusted p-value below 0.1? How many with `~ dex` alone?
2. Ask svaseq for three surrogate variables. Which cell line does the third set apart: the one
   whose two samples have the largest mean of `sv3`, in size?
