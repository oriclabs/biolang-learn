# Which kind of data should a cell trust?

**The question.** You measured genes and proteins in the same cells. The two suggest different groups. Which one is right?

**Why it matters.** Each kind of data sees some cells well and others badly. A panel of 25 antibodies says a lot about T cells and nothing about young cells it has no marker for. One fixed mix of the two would be wrong for many cells.

**The goal.** You let each cell decide how much its genes and its proteins count, and you group the cells by both. The method is called weighted nearest neighbours.

## What you will learn

- How a cell's weight for each kind of data is found.
- How to group cells and draw a map from two kinds at once.
- How to see what each kind misses alone.

## Data

30,672 cells from human bone marrow, with 17,009 genes and 25 surface proteins (Stuart and others, 2019). Bone marrow holds young cells as well as grown blood cells. The file names the type of each cell.

This lesson follows the first part of Seurat's guide. Its second part uses open chromatin in place of proteins.

## Step: Load the genes and the proteins.

Both parts lie in one file. `sc.load_seurat` takes the name of the part you want: `RNA` or `ADT`, for "antibody-derived tags".

## Step: Find the main directions of each.

Genes and proteins go through the same steps, but apart from each other. The genes are normalized as usual, the proteins with the centred log-ratio. All 25 proteins are used, because the panel was chosen by hand.

## Step: Weigh the two for each cell.

`sc.weighted_neighbors` asks a simple question for each cell: how well do its neighbours foretell its own values?

1. It takes the cell's 20 nearest cells by genes, and the 20 nearest by proteins.
2. It averages each set and compares the average with the cell itself.
3. The kind whose neighbours come closer gets the higher weight. The two weights add up to 1.

Then it finds the 20 nearest cells by both kinds together, using these weights.

## Step: Group the cells and draw their map.

The groups and the map are made from the joint neighbours. This gives 40 groups:

![Groups and known types on the joint map](figures/map.png)

The known types on the right lie well apart.

## Step: Compare with the maps of one kind alone.

![Known types by genes alone and by proteins alone](figures/alone.png)

On the left, by genes, the `CD4` and `CD8` T cells run into each other. On the right, by proteins, they are far apart. The young cells, whose names begin with `Prog`, are the other way round: the genes separate them better.

## Step: Look at known markers.

![Three proteins and three genes on the joint map](figures/markers.png)

The upper row shows proteins, the lower row genes. `MPO` marks young cells on the way to monocytes, and `AVP` marks stem cells. `TRDC` marks gamma-delta T cells and natural killer cells.

## Step: See which kind counts where.

![Weight of the genes in each type](figures/weights.png)

The young cells stand on the left: their genes count more. The T cells stand on the right, and regulatory T cells (`Treg`) last, with a mean gene weight of only 0.14. Their genes look much like those of other T cells. The protein `CD25` tells them apart.

## Common mistakes

- **Reading the weight as quality.** A low weight for the genes doesn't mean bad gene data. It means that the proteins describe this cell better.
- **Trusting distances on the map.** The islands of this map can move when a number changes in its last digit, also in Seurat. The neighbours and the groups stay the same.
- **Using too many components of the smaller kind.** With 25 proteins there are at most 24, and the guide uses 18.

## Exercises

1. For what percentage of the cells do the proteins weigh more than the genes?
2. Which joint group holds the most `Treg` cells? Say how many of its cells they are.
3. Do the same with the genes alone. What does the difference show?
