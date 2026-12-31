# K-means

**The question.** How many kinds of cells are there, and which cells belong together?

**Why it matters.** In a study of single cells nobody knows beforehand which cell is which. One lets the computer make groups. It always makes as many as it is asked for, whether they exist or not, so we need ways to judge them.

**The goal.** Sort 3,005 cells of the mouse brain into four and into five groups, and find out which groups are to be trusted.

## What you will learn

- How k-means works.
- What a silhouette width tells about a cell.
- Three ways to compare numbers of groups.
- How to test groups by drawing the cells again.

## Data

The activity of 9,715 genes in 3,005 cells of the brain of mice, a part of the data of Zeisel and others (2015). The file is 32 MB.

The lesson follows a chapter of [High dimensional statistics with R](https://carpentries-incubator.github.io/high-dimensional-stats-r/06-k-means.html), a course of the Carpentries Incubator,
and compares the numbers it prints with ours.

## Step: Which cells are alike?

We take the 500 genes that differ most, and from these two principal components.

K-means starts with four centres at random. Each cell goes to the nearest centre, each centre moves to the middle of its cells, and so on until nothing changes. The result can depend on the start, so we begin 30 times and keep the best.

## Step: What if we ask for five groups?

We get five. In the picture the new border runs right through the densest crowd of cells, where there is no gap.

## Step: Does each cell lie well in its group?

The **silhouette width** compares how far a cell is from its own group and from the next one. Near 1 is good, 0 is on the border, and below 0 the cell would be better off elsewhere.

The mean is 0.71 for four groups and 0.58 for five. The new group 4 has a mean of only 0.32, and some of its cells are below 0.

## Step: Which number of groups is best?

By silhouette three groups are best (0.73), closely followed by four (0.71). The sum of squares always falls when groups are added, so one looks for the bend in the line. It is at three or four as well.

The two do not decide for us. They say that five or more are hard to defend with these two components.

## Step: Would other cells give the same groups?

We draw 3,005 cells from the 3,005, some twice and others not at all, make groups from them, and see where all the cells go. We do so 50 times.

Of two cells in the same one of four groups, 98 percent or more stay together. With five groups it is only 91 percent for the weakest one.

The draws are random. R draws other cells, so its numbers differ slightly, by less than 0.02 here.

## Step: Are these the numbers of the course?

The two mean widths are what the course prints as numbers, and both agree. The rest are pictures.

## Exercises

1. What is the mean silhouette width of two groups?
2. How many cells of the five groups have a width below 0?
3. What does the sum of squares become when every cell is its own group?

## Common mistakes

- **Believing groups because the program made them.** It also makes them from pure noise.
- **Starting only once.** A bad start can end in a bad result.
- **Comparing group numbers of two programs.** Group 1 here may be group 3 there. We number them by size.
