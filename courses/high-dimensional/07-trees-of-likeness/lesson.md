# Trees of likeness

**The question.** Which samples are alike, and where does one group end?

**Why it matters.** A tree shows who is close to whom at every level, from pairs to large families. You need not decide on a number of groups beforehand. That is why most heat maps of genes have one at the side.

**The goal.** Build a tree of 37 blood samples, cut it, and find out what the groups are.

## What you will learn

- How to read a tree and its heights.
- What changes with the way groups are joined.
- Why correlation and distance find different things alike.
- How the Dunn index judges a cut.

## Data

**DNA methylation** of 37 blood samples: small chemical marks on the DNA, measured at 5,000 places, which we call sites. Values above zero mean that a site is mostly marked, values below that it is
mostly free. The age of each donor is known. A second small file has 398 points in the shape of two crescents.

The lesson follows a chapter of [High dimensional statistics with R](https://carpentries-incubator.github.io/high-dimensional-stats-r/07-hierarchical.html), a course of the Carpentries Incubator,
and compares the numbers it prints with ours.

## Step: Which samples are alike?

At first each sample stands alone. The two nearest are joined, then the next, until all are one. The height of a join says how far apart its two sides are. Here that is the distance of their two most distant members, called **complete linkage**.

## Step: Where do we cut?

A cut at height 50, the red line, gives four groups with 12, 6, 6 and 13 samples. At 45, the blue line, the first falls into two of six.

The picture shows only two of 5,000 sites. The tree used all of them, so the groups overlap here.

## Step: What are the groups?

The course leaves this open. But the record of the data at GEO says that each sample holds one kind of blood cell. We compare:

| Group | Kind of cell |
|---|---|
| 1 | neutrophils and monocytes |
| 2 | natural killer cells |
| 3 | B cells |
| 4 | both kinds of T cells |

Not one of the 37 samples is in a wrong group. With five groups the neutrophils and the monocytes part, again without a mistake. The tree was never told about cells.

## Step: Does it matter how groups are joined?

Here are eight ways to measure how far apart two groups are, each cut into two. `single` takes the nearest members and follows the crescents, as do `ward.D` and `average` with these points. `complete` cuts across.

No way is always best. `single` tends to make long chains when there are points between the groups.

## Step: What does alike mean?

Sample c is sample a with 5 added to each value. By plain distance a is nearer to b. By correlation a and c are the same, since they go up and down together.

Which is right depends on the question. For genes the pattern often matters more than the level.

## Step: How good is a cut?

The **Dunn index** divides the smallest distance between two groups by the largest within one. Higher is better. Among 2 to 10 groups it is best for four, and so is the silhouette width.

It is highest of all at the lowest cuts, where nearly every sample is alone. So it is of use only for cuts that make sense.

## Step: Are these the numbers of the course?

For nine and for five groups we compare who is in which group, one by one.

## Exercises

1. How many samples are in the larger of two groups?
2. And when groups are joined by their nearest members?
3. Do the four groups differ in age?

## Common mistakes

- **Reading the order from left to right as likeness.** Two neighbours may be far apart. Only the height of the join counts.
- **Choosing the linkage by the nicest result.** Decide before you look, or say that you tried several.
- **Leaving out what is known about the samples.** A look at their record can explain a group at once.
