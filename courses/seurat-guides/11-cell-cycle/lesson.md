# Are these cells different, or just dividing?

**The question.** Two cells of one type can look quite unlike while one of them divides. How do you keep that out of your analysis?

**Why it matters.** A dividing cell copies its DNA and splits. Hundreds of genes go up and down with these phases. In growing tissue this can be the strongest difference between cells, and it hides the one you look for.

**The goal.** You give each cell a score for two phases, take the phases out of the data, and learn when to take out only a part.

## What you will learn

- How to see that the cell cycle shapes your components.
- How to score the phases with lists of known genes.
- How to remove the scores from every gene.
- Why it is sometimes better to remove only the difference between the scores.

## Data

774 young blood cells from mouse bone marrow, with 24,193 genes (Nestorowa and others, 2016). The archive also holds a list of 97 genes that mark two phases: 43 for S, when the DNA is copied, and 54 for G2/M, when the cell prepares to split and splits. A cell in neither is called G1 here.

## Step: Load the cells.

The table has a line for each gene and a column for each cell. Its gene names are in capitals, like those of human genes, so they fit the list.

## Step: See where the cell cycle hides.

Most of the first components separate kinds of blood cells. Components 8 and 10 are different:

![Genes and cells at both ends of components 8 and 10](figures/cycle-components.png)

`TOP2A`, `UBE2C`, `NUSAP1` and `CENPF` are genes of dividing cells. So these components show the cell cycle and not a kind of cell.

## Step: Score each cell for its phase.

`sc.cell_cycle` averages the genes of a list in each cell. It takes away the average of other genes that are read about as often. The higher score names the phase. If both scores are below zero, the cell is in G1.

This gives 287 cells in G1, 319 in S and 168 in G2/M. Known genes agree:

![Four marker genes in each phase](figures/ridges.png)

`PCNA` and `MCM6` help to copy DNA and are highest in S. `TOP2A` and `MKI67` are highest in G2/M.

Next come components made from the list alone. They set the phases apart, as they should:

![The phases by the genes of the cell cycle](figures/before.png)

## Step: Take the cycle out.

For each gene, `sc.scale` fits a line on the two scores and keeps only what the line doesn't explain. The same picture now mixes the phases:

![The phases after both scores are taken out](figures/without.png)

The components of the whole data change too. Component 8 no longer splits the cells by phase but by genes of antibodies and haemoglobin.

## Step: Take out only the difference between the phases.

In this tissue, stem cells rest and their offspring divide. "Dividing or not" is then real biology, and taking it out would blur the two. So you remove one number instead: the S score minus the G2/M score.

![The phases after the difference is taken out](figures/difference.png)

Resting cells stay on the left and dividing cells on the right. Among the dividing cells, S and G2/M are mixed.

## Common mistakes

- **Removing the cycle by habit.** First look whether it shapes your components at all.
- **Removing it where it means something.** In a tumour or among stem cells, use the difference.
- **Trusting the name of the phase.** It is a guess from two scores. The removal uses the scores, not the names.

## Exercises

1. How many cells are not in G1?
2. Which of the components 6 to 10 still has `TOP2A` among its ten strongest genes after both scores are taken out?
3. Use 5 control genes for each marker instead of 43. How many cells get another phase?
