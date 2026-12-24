# Principal components by hand

**The question.** Each cell is described by thousands of genes. How can two numbers say which cells are alike?

**Why it matters.** Almost every step after this one works on **principal components**, not on genes: grouping the cells, joining the samples, drawing the map. If you have done it once
by hand, those steps stop being magic.

**The goal.** Follow the sixth lesson of Harvard's single-cell course: take four cells and two genes, work out the principal components step by step, and compare them with a ready-made
function.

## What you will learn

- Why the data are moved to the centre first.
- What a covariance matrix tells you.
- What eigenvalues and eigenvectors are good for.
- Why the same analysis can give a mirror image.

## Data

Four made-up cells and two genes. They are written in the program, so there is nothing to download.

| Cell | Gene A | Gene B |
|---|---|---|
| Cell_1 | 0 | 4 |
| Cell_2 | 12 | 30 |
| Cell_3 | 65 | 57 |
| Cell_4 | 23 | 18 |

## Step: Make four cells.

With two genes, each cell is a point on paper: gene A to the right, gene B upwards.

![The four cells](figures/raw.svg)

With 14,000 genes, each cell is a point in a space with 14,000 directions. Nobody can draw that, but the arithmetic stays the same.

## Step: Move the centre to zero.

The centre is the mean of each gene: 25 for gene A and 27.25 for gene B.

![The centre of the cells](figures/centre.svg)

Subtract it from every cell. The points keep their places relative to each other, and the centre is now at zero.

![The cells around zero](figures/centred.svg)

## Step: Measure how the genes vary together.

The **variance** says how far one gene spreads. The **covariance** says whether two genes rise and fall together:

- above zero: when one is high, the other tends to be high
- below zero: when one is high, the other tends to be low
- near zero: they don't follow each other

For each cell, multiply its distance from the centre in gene A by its distance in gene B. Add these up and divide by the number of cells less one.

| | Gene A | Gene B |
|---|---|---|
| Gene A | 799.33 | 584.67 |
| Gene B | 584.67 | 506.25 |

The corner values are the variances. The other two are the covariance, and they are the same number: A with B is B with A. Here it is large, so the two genes tell much the same story.

## Step: Find the directions.

We look for the direction in which the cells spread most. Such a direction is an **eigenvector** of the covariance matrix, and its **eigenvalue** is the variance along it.

| Direction | Eigenvalue | Weight of gene A | Weight of gene B |
|---|---|---|---|
| 1 | 1255.54 | 0.788 | 0.615 |
| 2 | 50.04 | 0.615 | -0.788 |

The second direction stands at a right angle to the first. To check the result, multiply the covariance matrix by the first direction. You get the same direction again, 1255.54 times as long. The program prints
the difference, which is zero, or as close to it as a computer gets.

## Step: Turn the cells.

Multiply each cell's two values by the weights of a direction and add them up. That is the cell's **score** on this component.

The eigenvalues add up to the whole variance. The first is 96.17% of it and the second 3.83%.

![The cells on their principal components](figures/by_hand.svg)

Look at the two axes: the first runs from -50 to 50, the second only from -12 to 12. If we kept just the first number of each cell, we would lose less than 4% of the
differences. That is the whole point. Real data go from 14,000 genes to about 40 numbers in the same way.

## Step: Compare with the ready-made function.

BioLang's `pca`, R's `prcomp` and Python's `PCA` do all of this in one call. The centre, the eigenvalues and the sizes of the weights are the same.

![The components from the ready-made function](figures/ready_made.svg)

But this figure is the mirror image of the one before. **A direction and its opposite are the same line**, and each program picks one of the two. So nobody is wrong. Never read
anything into left and right, or up and down, on such a figure. Only the distances count.

In the tables below, each direction is turned so that gene A has a positive weight. That makes them comparable.

## How many components are there?

Never more than there are genes, and never more than there are cells. Usually the first few dozen hold what matters, and the rest is noise.

## Common mistakes

- **Forgetting to centre.** Then the first direction only points from zero to the cloud of cells.
- **Reading meaning into the sign.** Another program, or another version, can flip it.
- **Trusting the picture when the percentages are small.** If two components hold 10% of the variance, 90% of the differences are not in the figure.

## Exercises

1. What is the variance of gene A, and what is the covariance of gene A with itself?
2. Is the covariance of gene B with gene A the same as that of gene A with gene B?
3. The first component holds how many times as much variance as the second?
