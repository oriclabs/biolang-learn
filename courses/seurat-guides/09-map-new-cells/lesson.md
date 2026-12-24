# Can old cells name the new ones?

**The question.** You have a set of cells with known types. New cells arrive from another laboratory. Can you name them without grouping them again?

**Why it matters.** Naming cells by hand takes days, and two people rarely choose the same names. A good reference gives every new experiment the same names within minutes.

**The goal.** You join two studies of the human pancreas into a reference. Then you use it to name the cells of two other studies, and you check the names.

## What you will learn

- How to build a reference from studies made with different methods.
- How anchors carry names from one set of cells to another.
- How to judge the names you get, also without knowing the truth.
- How to draw new cells on an old map.

## Data

14,890 cells from the islets of the human pancreas, in eight datasets made with five methods. Four of the datasets come from one method, inDrop. The file names the type of each cell, taken from an earlier study of these datasets.

## Step: Load the cells of eight studies.

The column `tech` names the method. The lesson uses four of the five: CEL-Seq2 and Smart-seq2 for the reference, CEL-Seq and Fluidigm C1 as the new cells.

## Step: Group the cells of two of them.

First without joining them:

![Two studies, not joined](figures/apart.png)

The same cell type appears twice, once for each method. Of 19 groups, 16 belong almost entirely to one method. A reference like this would teach the method and not the cell type.

## Step: Bring the two together as a reference.

`sc.integrate_layers` finds pairs of cells that match across the two studies, and moves the studies on top of each other:

![Two studies, joined](figures/together.png)

Now each type lies in one place, and both methods are in it.

## Step: Name the cells of two other studies.

This works in two moves:

1. `sc.transfer_anchors` puts the new cells into the components of the reference. It then looks for pairs of cells, one old and one new, that are among each other's nearest. These 2,747 pairs are the anchors.
2. `sc.transfer_labels` lets the anchors near a new cell vote with the names of their old cells. The name with the most weight wins. Its share of the vote is the score.

The new cells' own values are not changed. In the step before, the studies were moved. Here only names travel.

## Step: Check the names.

These cells came with names of their own, so you can compare. 1,579 of 1,642 are right, which is 96 percent.

One name stands out: 15 cells are called macrophage, and only 2 are. The reference has few macrophages, so a handful of anchors decides.

Often you have no names to compare with. Then look at genes that are known to mark a type:

![Known marker genes by the name given](figures/violins.png)

`REG1A` marks acinar cells, `PPY` gamma, `SST` delta, `VWF` endothelial and `SOX10` Schwann cells. Each is high where it should be. `GHRL` marks epsilon cells. No cell got that name, but two cells among the gamma cells have a lot of it. They were missed.

## Step: Put the new cells on the reference's map.

`sc.place_on_umap` leaves the old map as it is and finds a place for each new cell:

![The reference and the new cells on one map](figures/mapped.png)

The new cells land on their types. So you can compare any later experiment on the same map.

## Common mistakes

- **Expecting new types.** A new cell always gets a name from the reference, even if its type is missing there.
- **Trusting every name alike.** Look at the score. A low one means that the anchors disagreed.
- **Judging by the total.** 96 percent right says little about a type with 15 cells.

## Exercises

1. How many cells have a score below 0.75, and what percentage of them have the right name?
2. Which wrong name was given most often, and to which type?
3. What names did the epsilon cells get?
