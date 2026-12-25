# A reference of genes and proteins names new cells

**The question.** You have cells from eight donors, with genes only. Someone else has a well-studied set of the same tissue, with genes and surface proteins. Can their cells name yours, and even guess your proteins?

**Why it matters.** Naming groups by hand takes long, and two people name them differently. One reference gives every donor the same names on the same map.

**The goal.** You map 40,000 bone marrow cells of eight donors onto a reference of 30,672 cells. Each gets a type, a score, a place on the reference's map and a guess of its proteins.

## What you will learn

- What a supervised PCA is and why a reference of two measurements needs one.
- How to map one donor after another onto the same reference.
- How to check the names with marker genes and guessed proteins.

## Data

- **Reference:** 30,672 bone marrow cells, each measured for its genes and 25 surface proteins, with the authors' names for 27 types.
- **New cells:** bone marrow of eight donors from the Human Cell Atlas, 5,000 cells each, genes only.

## Step: Load the reference and draw its map.

Genes and proteins each say which cells are alike. The **weighted neighbours** of the lesson on two kinds of data combine both, cell by cell. The authors kept these neighbours in their file, and the map is drawn from them.

![The reference, coloured by type](figures/reference.png)

## Step: Find the components that carry both genes and proteins.

The new cells have no proteins. So we need components made of genes alone that still hold what genes and proteins together show. A **supervised PCA** finds them: it looks for the mixtures of genes that best follow the weighted neighbours.

An ordinary PCA would follow whatever varies most in the genes, and could miss types that only the proteins tell apart.

## Step: Map the cells of eight donors.

Each donor is mapped alone:

1. Its cells are placed on the supervised components.
2. Pairs of new and reference cells that are each other's neighbours become anchors.
3. Through the anchors, each new cell takes over a type, a score, 25 protein levels and a place on the map.

![Two donors on the reference's map](figures/two-donors.png)

Both donors stand on the same map with the same colours, so you can compare them directly. The reference itself never changes.

## Step: Look at all donors together.

![All eight donors](figures/all-donors.png)

Do the names hold? First, three genes known for one type each: *TRDC* for gamma-delta T and NK cells, *MPO* for early myeloid cells, *AVP* for stem cells.

![Three marker genes](figures/genes.png)

Second, the scores of three types. Each is high in one place only:

![Scores of three types](figures/scores.png)

Third, the guessed proteins. CD16 is high in CD16 monocytes and NK cells, CD161 in MAIT cells, as it should be:

![Three guessed proteins](figures/proteins.png)

## Common mistakes

- **A reference of another tissue.** Every cell gets the most similar name there is, even when its own type is missing from the reference. Look for low scores, and draw a new map of both sets together.
- **Taking close relatives at face value.** The kinds of CD8 memory cells have scores near 0.5: the reference cannot tell them apart well in these data.
- **Testing guessed proteins.** They come from the reference and are no measurement of your cells.

## Exercises

1. Which type has the lowest average score?
2. Which donor has the largest share of stem cells (HSC)?
3. How many of all cells have a score below 0.5?
