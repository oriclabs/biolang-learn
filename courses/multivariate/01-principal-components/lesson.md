# Principal components

**The question.** We measured six things on each bird. In how many ways do the birds really differ?

**Why it matters.** Many measurements say nearly the same: a heavy bird also has long wings. Principal components put what belongs together into one new number. In genetics and RNA studies it is often the first picture made.

**The goal.** Reduce six measurements of 925 finches to two components, read what they are made of, and repeat this with penguins.

## What you will learn

- Why measurements are standardised first.
- How to read a scree plot, loadings and a biplot.
- How to tell which component separates known groups.

## Data

Finches of the Galapagos Islands from a study by Peter and Rosemary Grant ([2020](https://doi.org/10.1073/pnas.2000388117)), without the hybrids. And 344 penguins from the data set palmerpenguins.

The lesson follows a chapter of the [multivariate course](https://cambiotraining.github.io/stats-mva/materials/mva-pca.html) of the University of Cambridge. The step "Which component separates the species?" is ours.

## Step: Look at the measurements

There are three species: 702 *fortis*, 27 *fuliginosa* and 196 *scandens*. Heavy birds have long beaks. But at the same weight, the beak of a *scandens* is longer.

## Step: Find the components

Weight is in grams and beaks are in millimetres. We first give each column mean 0 and standard deviation 1, or the column with the largest numbers would decide everything.

The first component holds 65 percent of the variance and the second 21. After that the scree plot is nearly flat. Two numbers per bird keep 87 percent of what six numbers said.

## Step: What is each component made of?

The loadings are the weights of the measurements in each component.

- **PC1** takes about the same from all six. It is the size of the bird.
- **PC2** sets depth and width of the beak against length of the beak and the leg (tarsus). It is the shape: a blunt beak or a slender one.

In the biplot points are birds and arrows are measurements. Arrows that point the same way belong together.

The sign of a component means nothing. Two programs may show the same picture mirrored, so we fix the sign and compare sizes with the course.

## Step: Which component separates the species?

For each component we ask how much of its variance lies between the species: 47 percent for PC1 and 50 for PC2. For all others it is at most 5.

So size and shape are both needed to tell these species apart. The analysis never saw the names of the species.

## Step: Do the same for penguins

Two penguins lack measurements, so 342 remain. PC1 and PC2 hold 88.2 percent.

88 percent of the variance of PC1 lies between the species: Gentoo penguins are large, with long flippers and shallow bills. PC2 is almost only the bill, and helps to split Adelie from Chinstrap.

Look at PC3 as well: it holds only 9 percent, yet 42 percent of it lies between the species. A small component can matter.

## Exercises

1. How many components of the finches are needed to keep 95 percent of the variance?
2. Without standardising, what share of the variance does PC1 hold?
3. How strongly are beak length and beak depth correlated, over all finches and in *fortis* alone?

## Common mistakes

- Leaving out the standardising when the units differ.
- Reading meaning into the sign of a component.
- Taking the largest component for the most interesting one.
