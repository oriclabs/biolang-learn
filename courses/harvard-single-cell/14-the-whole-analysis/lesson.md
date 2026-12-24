# The whole analysis

**The question.** How do the steps of this course fit together, from raw counts to named cells?

**Why it matters.** You met each step on its own. In your own work you run them one after another, and each choice changes everything that comes after it.

**The goal.** The last lesson of Harvard's single-cell course looks back at the workflow. Here you do more than read about it: one short program runs all of it, and names the groups by a rule instead of by eye.

## What you will learn

- The order of the steps, and why it is this one.
- Which lesson to go back to for each step.
- How to let a program propose the name of each group.
- How to check such a name.

## Data

The untreated and the treated blood cells of lesson 3, as 10x Genomics gives them.

## Step: Keep the good cells.

A barcode is a cell only when it holds enough molecules and genes, and not too much from the mitochondria (lessons 3 to 5). Do this first: poor cells would form groups of their own.

## Step: Normalize each sample and join the two.

Cells differ in how many molecules were read, so the counts are made comparable (lesson 7). Then the samples are joined by pairs of cells that look most alike (lessons 8 and 9). Joining isn't always needed. Look at the map without it first.

## Step: Group the cells and draw the map.

Principal components keep the main differences (lesson 6). Each cell is linked to its nearest neighbours, and cells with many links form a group (lesson 10).

![The groups](figures/groups.png)

Your own run can give one group more or less than the one shown here, and other numbers. The method makes random choices.

## Step: Name each group from genes that are known.

In lessons 11 and 13 you named the groups by eye. That is hard to repeat, and the numbers of the groups change. So here a rule does it: take the known genes of each type, see how far each group stands above the others in them, and give the group the type with the highest mean.

![The cells with their names](figures/named.png)

The names depend much less on the random choices than the groups do. Compare the number of cells of each type between BioLang and Seurat.

## Step: Check the names with the strongest markers.

A rule always gives an answer, even when none of the types fits. So look at the strongest markers of each type, found without the list of known genes. B cells should show genes of antibodies, such as `IGHM`, and NK cells `GNLY`.

## Which step is in which lesson

| Step | Lesson |
|---|---|
| Load the counts | 3, 4 |
| Keep the good cells | 5 |
| Principal components | 6 |
| Normalize, look for unwanted differences | 7 |
| Decide whether to join, and join | 8, 9 |
| Group the cells | 10 |
| Check the groups | 11 |
| Find markers, name the cells | 13 |

## Common mistakes

- **Running it once, from top to bottom.** Look at the plots after each step, and go back when something is odd.
- **Believing the rule.** It knows only the types you listed. A type that is missing gets the name of the nearest one.
- **Forgetting the order.** Filter, then normalize, then join, then group.

## Exercises

1. How many cells of each sample are kept if a cell needs at least 1000 molecules instead of 500?
2. How many cells of each sample are left out only because the log of their genes divided by the log of their molecules is 0.8 or less?
3. In how many of the kept cells is `CD3D` seen, in each sample?
