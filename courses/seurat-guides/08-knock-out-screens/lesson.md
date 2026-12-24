# Which cells did a knock-out change?

**The question.** You switch off one gene in each cell. In which cells did it work?

**Why it matters.** CRISPR cuts a gene, but the cell often repairs the cut without harm. Such cells carry the guide and still behave as before. Counted as knock-outs, they hide the real effect.

**The goal.** You take away the differences that have nothing to do with the knock-outs, and then sort the cells of each target into changed and unchanged. This method is called Mixscape.

## What you will learn

- Why clustering a screen shows the cell cycle instead of the knock-outs.
- How to compare each cell with its nearest untouched cells.
- How to split the cells of one target into two kinds.
- How to check the split with a protein that played no part in it.

## Data

20,729 human THP-1 cells, activated so that they show the protein PD-L1 (Papalexi and others, 2021). Each cell got one of 107 guides: 98 against 25 genes, and 9 that cut nothing. The experiment has three replicates, and four surface proteins were counted too.

## Step: Load the cells and their guides.

The column `gene` names the target of each cell. `NT` stands for "non-targeting": guides that cut nothing. These 2,386 cells are the controls.

## Step: Look at the cells by their genes.

The usual steps give this map:

![The cells before](figures/before.png)

The replicates lie apart, and the cells that divide form their own arm on the right. The controls are everywhere among the other cells. So the map shows how cells grow, and hardly what the knock-outs did.

## Step: Compare each cell with its nearest untouched cells.

For each cell, `sc.perturbation_signature` finds the 20 most similar controls of the same replicate. It takes the cell's values away from their average. The cell and its neighbours are in the same phase of the cell cycle, so the phase cancels out. What remains is the effect of the knock-out.

![The cells after](figures/after.png)

Replicates and phases are now mixed. On the right stands a group with few controls in it: cells that a knock-out really changed.

## Step: Find the cells that a knock-out changed.

For each target, `sc.find_perturbed` does this:

1. It finds the genes that differ between the target's cells and the controls. With fewer than 5 genes, all cells count as not perturbed.
2. It gives each cell a score: how far it moved in the direction of the change.
3. It splits the scores into two bell curves. One has the shape of the controls. The other belongs to the changed cells.
4. A cell with a chance over one half of being changed is a knock-out (`KO`). The others are not perturbed (`NP`).

It repeats this until no cell changes sides. 11 of the 25 targets have changed cells:

![Share of changed cells by guide](figures/guides.png)

Guides for one gene differ much. The fourth guide for `STAT1` changed only 6 percent of its cells, the second 90 percent.

## Step: Look at one target closely.

`IFNGR2` is a part of the receptor for interferon gamma. These are the scores of its cells and of the controls:

![Scores of the cells with a guide for IFNGR2](figures/scores.png)

The changed cells form their own hill. The others lie where the controls are. For most cells the chance is close to 0 or 1, so few are in doubt:

![The chance of being changed](figures/chance.png)

The 20 strongest genes of the interferon answer are low in the changed cells only:

![Genes of the interferon answer](figures/heatmap.png)

Last comes the independent check. Interferon makes cells show PD-L1. A cell that cannot sense it should show less. The protein was not used for the split, and still it is low in the `KO` cells and normal in the `NP` cells:

![The protein PD-L1 by target and kind](figures/pd-l1.png)

## Step: Set the knock-outs apart on one map.

Discriminant analysis looks for the directions that best separate known labels. Here the labels are the targets, and only changed cells and controls are used:

![Changed cells and controls](figures/lda.png)

`IFNGR1`, `IFNGR2`, `JAK2` and `STAT1` lie together. They are parts of one signal chain, so losing any of them has nearly the same effect.

This map was made with the labels. It shows how the known groups relate. It is no proof that they exist.

## Common mistakes

- **Counting every cell with a guide as a knock-out.** Here 24 to 82 percent of a working target's cells changed.
- **Reading "NP" as "the guide did not cut".** It can also mean that losing the gene changes nothing in these cells.
- **Too few controls.** Every comparison rests on them, in each replicate.

## Exercises

1. Which target has the largest share of changed cells, in percent without decimals?
2. How many genes differ between the `SMAD4 KO` cells and the controls, with an adjusted p-value under 0.05?
3. The changed cells of which target show the least PD-L1 protein?
