# How far apart are two samples?

**The question.** Two kidneys and a colon, each with 22,215 genes measured. Which two are most alike?

**Why it matters.** Clustering, heatmaps, maps of samples and maps of cells all start from one thing: a distance between samples. If you understand the distance, you understand what these pictures can show.

**The goal.** Follow the chapters on distance and on the motivation for principal components: measure distances with thousands of genes, then keep them with fewer numbers.

## What you will learn

- How to measure a distance with thousands of coordinates.
- How to turn data without changing any distance.
- Why one number can sometimes replace two.

## Data

22,215 genes of 189 human samples from 7 tissues, and heights of 100 pairs of twins that the program makes up.

## Step: Measure the distance between two points.

On paper, Pythagoras gives the distance: the square root of the sum of the squared differences. From (0, 0) to (1, 1) it is √2, about 1.41.

## Step: Measure the distance between two samples.

A sample is a point too, but with 22,215 coordinates, one for each gene. The formula stays the same: take the difference for each gene, square, add up, take the root.

Samples 1 and 2 are both kidneys. Their distance is 85.9. Sample 87 is a colon, and it lies 122.9 away from sample 1. The number itself has no meaning. Only comparisons do.

With matrices the same sum is one product of the row of differences with itself. The course writes this formula without the square root. Its code has the root.

## Step: Measure all distances at once.

189 samples have 17,766 pairs. For every single sample, the nearest other one comes from the same tissue. That is a good sign for the data.

The table shows the average distances. The two parts of the brain, cerebellum and hippocampus, are closest among the different tissues.

## Step: Turn two measurements into one.

A small example shows how to save numbers. Here are the heights of 100 pairs of twins. Twins are about equally tall, so the points lie along a line.

Instead of the two heights, take their **average** and their **difference**. Nothing is lost: you can compute the heights back. But the difference is small for every pair. Nearly all information sits in the average.

There is a flaw. The distance between the first two pairs was 1.14, and now it is 0.83.

## Step: Keep the distances with a rotation.

If you scale the two new numbers correctly, the change is only a turn of the picture. A turn moves no point closer to another. Now all 4,950 distances are the same as before.

A matrix that does this is called **orthogonal**.

## Step: Drop one dimension.

Keep only the first new number and forget the second. The distances hardly change: their correlation with the true ones is 0.996. This one number holds 97% of the variance.

That is the idea of **principal component analysis**. The first principal component is the direction in which the points differ most. The next lesson finds it for thousands of genes.

## Common mistakes

- **Comparing distances between different data sets.** They depend on the number of genes and on the scale.
- **Forgetting the log.** On raw counts, a few very active genes decide the whole distance.
- **Mixing units.** If one column is in grams and another in kilometres, scale them first.
- **Reading a distance as a reason.** Two samples can be close because they were measured on the same day.

## Your own data

`dist_matrix(m, "euclidean")` gives the distances between the rows of a matrix. Genes are usually in the rows, so use `transpose(m)` to compare the samples.

## Exercises

1. Two samples have three genes, with the values 1, 2, 3 and 4, 6, 3. What is their distance?
2. What is the distance between samples 1 and 87 if you use only the first 5,000 genes?
