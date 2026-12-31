# K-means clustering

**The question.** Can a computer find the groups in data without being told what they are?

**Why it matters.** Often nobody knows the groups: types of cells, subtypes of a disease. K-means always gives an answer. So you need to know when to believe it.

**The goal.** Cluster penguins and finches by two measurements, choose the number of clusters, and check the result against the true species.

## What you will learn

- How k-means works.
- How the elbow plot and the silhouette help to choose the number of clusters.
- What shape of groups k-means cannot find.

## Data

344 penguins from the data set palmerpenguins, and beaks of 651 finches from the book "40 Years of Evolution" by Peter and Rosemary Grant ([data](https://doi.org/10.5061/dryad.g6g3h)).

The lesson follows a chapter of the [multivariate course](https://cambiotraining.github.io/stats-mva/materials/mva-kmeans.html) of the University of Cambridge. The comparisons with the species and the silhouettes are ours.

## Step: Look at the penguins

Depth and length of the bill show three clouds, one for each species.

## Step: Make three clusters

K-means puts three centres at random places. Each penguin joins the nearest centre, each centre moves to the middle of its penguins, and this repeats until nothing changes.

The result depends on the start. So we start 100 times and keep the best: the smallest sum of squares within the clusters. We also number the clusters by size, as their numbers mean nothing.

## Step: Did the clusters find the species?

Mostly. 317 of 342 penguins are in the cluster of their species and 25 are not. Chinstrap is the hardest, as its cloud touches both others.

## Step: How many clusters are there?

More clusters always fit better, so the sum of squares can only fall. The elbow plot looks for the bend, here at 3.

The **silhouette** compares, for each penguin, the distance to its own cluster with that to the next one. It is near 1 for clear clusters and near 0 between two. The mean is highest at 3 clusters: 0.52.

## Step: Two clusters of finches

These finches belong to two species, and in the plot they form two long, parallel clouds. We ask for two clusters.

## Step: Did it work this time?

No. 147 *fortis* are in the cluster with most of the *scandens*, and 22 *scandens* are in the other one. That is 169 of 651 birds. The course takes the two clusters for the two species. The count shows that they are not.

K-means looks for round clusters. These clouds are long, so it cuts across them, into small beaks and large beaks. The silhouette is even higher for three clusters (0.49) than for two (0.41).

A cluster is an answer to "what lies close together", and not to "which species is this".

## Exercises

1. How many penguins are in a cluster of mostly another species?
2. How many are it if the measurements are not standardised?
3. And with all four measurements, standardised?

## Common mistakes

- Believing clusters because the program returned them.
- Starting only once.
- Expecting k-means to find long or nested groups.
