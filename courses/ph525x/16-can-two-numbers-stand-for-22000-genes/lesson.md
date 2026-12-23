# Can two numbers stand for 22,000 genes?

**The question.** A sample has 22,215 numbers. You want to draw it as one point on paper. Which two numbers should you use?

**Why it matters.** The map of samples, called a PCA or MDS plot, is the first figure of nearly every genomics study. It shows groups, mix-ups and batches at a glance. You should know how much it leaves out.

**The goal.** Follow the chapters on the singular value decomposition and on multidimensional scaling: take data apart, rebuild them from fewer pieces, and draw the map in two ways.

## What you will learn

- What the singular value decomposition, the SVD, does.
- How to see how much a component holds.
- How to make and read a map of samples.

## Data

The 189 samples from 7 tissues of the last lesson, and the made-up twins.

## Step: Let the SVD find the rotation.

In the last lesson we turned the heights of twins into average and difference by hand. The SVD finds such a turn by itself. Apart from the sign, its numbers are nearly ours: 1.001 and 0.999 where we had 1.

It splits a table Y into three parts, Y = U D Vᵀ:

- **V** holds the directions among the samples, the most important first.
- **D** says how much each direction holds.
- **U** says how much each gene takes part.

The sign of a direction is arbitrary. In all our programs the first sample is positive, so that the results can be compared.

## Step: Rebuild 500 genes from their components.

Take 500 genes at random, each scaled to mean 0 and SD 1. With all 189 components you get the table back without any error. The same holds with only 185: this experiment contains the same sample twice, four times over.

The first component holds 20% of the variability, the first ten hold 67%. Half of them, 95, lose just 4%. You can compute the loss from D alone, without rebuilding anything. The boxplots show what is left over in each sample. It is close to 0.

The course's text speaks of 100 genes and of 94 columns. Its code uses 500 and 95.

## Step: See what repeated columns do.

Why does this work? Because the columns resemble each other. If two columns are the same apart from a little noise, one component holds 99.99%. The same is true for 25 such columns. The more alike your samples are, the fewer components you need.

## Step: Draw a map of the samples.

Take the 99 samples of kidney, colon and liver, now with all genes. Remove the mean of each gene first. Then use the first two components as x and y. The three tissues form three clear groups.

These two numbers hold 34% and 19% of the variability. That is just over half, from 2 numbers instead of 22,215.

Components 3 and 4 hold 9% and 5%. They split the kidneys into groups. So a map of the first two can hide something: look at the next ones too.

## Step: Draw it from the distances alone.

**Multidimensional scaling**, MDS, starts from a table of distances and asks for a map that fits them, as if you drew a country from a table of distances between its towns.

With ordinary distances the answer is the same as before. The second plot shows both maps against each other: all points lie on the line.

The distances on the map are not the true ones. Their correlation is 0.91. Good enough for a picture, but not exact.

## Common mistakes

- **Forgetting to remove the mean of each gene.** The first component then only shows which genes are active everywhere.
- **Reading meaning into left and right, or up and down.** The signs are arbitrary.
- **Looking at two components only.**
- **Not saying how much the axes hold.** Write the percentages on the axes.
- **Taking a map as a test.** It shows where to look. It proves nothing.

## Your own data

`svd(m)` gives `u`, `d` and `vt`. Centre the rows of `m` first. The place of sample j along component i is `d[i]` times cell (i, j) of `vt`. If you have only distances, `cmdscale(d, 2)` draws the map.

## Exercises

1. The singular values of a table are 6, 3 and 2. Which share of the variability does the first component hold?
2. A table has three rows. The second is twice the first, and the third is five times the first. How many components do you need to rebuild it?
