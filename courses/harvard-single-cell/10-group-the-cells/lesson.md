# Group the cells

**The question.** Your 29,629 cells are joined. Which of them belong together?

**Why it matters.** One cell alone tells you little, because most of its genes were missed. A group of similar cells shows a clear picture, and each group should turn out to be a type of cell.

**The goal.** Follow the tenth lesson of Harvard's single-cell course: choose how many principal components to use, link each cell to its neighbours, draw a map, and group the cells at five levels of detail.

## What you will learn

- How to read a heatmap of components and an elbow plot.
- What a graph of neighbours is.
- What the map called UMAP shows, and what it doesn't.
- How the resolution changes the number of groups.

## Data

| Folder | What it holds |
|---|---|
| `ctrl_raw_feature_bc_matrix` | untreated cells |
| `stim_raw_feature_bc_matrix` | cells treated with interferon beta |

The program begins by keeping the good cells and transforming each sample, as in lesson 9.

## Step: Join the samples.

This is the join of lesson 9, done again so that the program stands on its own.

## Step: Look at the components.

A principal component is a weighted sum of genes. The genes with the largest weights tell you what it separates:

- `PC_1` puts ribosome genes such as `RPL3` against `FTL` and `TIMP1`: lymphocytes against monocytes.
- `PC_2` puts `GNLY` and `NKG7` against `CD74` and `CD79A`: NK cells against B cells.

The heatmap shows the 250 cells at each end of a component, with the genes that weigh most:

![Heatmap of the first nine components](figures/heatmap.png)

Yellow is high and magenta is low. A useful component has four clear blocks. When the blocks blur, the component holds mostly noise.

## Step: Choose how many components.

![Spread of each component](figures/elbow.png)

The spread falls steeply and then flattens. The bend, called the elbow, lies near component 8 to 10, but the line keeps falling until about 30. With SCTransform the later components do little harm, so the course takes 40.

## Step: Connect each cell to its neighbours.

Each cell is linked to its 20 nearest cells, measured on the 40 components. Then the links are weighed: two cells that share many neighbours get a strong link, and those that share few lose theirs. The result is a graph of shared neighbours.

## Step: Draw a map of the cells.

UMAP lays the cells out on a flat map so that neighbours stay neighbours:

![Map of the cells by sample](figures/map_sample.png)

Both samples lie in every island, so the join worked.

**Read the map with care.** Cells close together are alike. But the distance between two islands, their size and their direction mean little. With another seed the whole map may be turned or mirrored.

## Step: Group the cells.

The Leiden method looks for groups with many links inside and few to the outside. The resolution sets how fine they are: a higher number gives more and smaller groups.

At resolution 0.8:

![Groups at resolution 0.8](figures/map_0.8.png)

At 0.4:

![Groups at resolution 0.4](figures/map_0.4.png)

The groups are numbered by size. The islands stay the same at both levels, and only the large ones are cut differently.

**Which resolution is right?** None is right by itself. The course goes on with 0.8, and lessons 11 and 13 check whether each group makes sense.

## Why your groups may differ

Leiden visits the cells in random order. BioLang and Seurat start from the same graph, yet end with 16 and 17 groups here. Seurat changes in the same way when you give it another seed. What should stay is the broad picture: the monocytes, B cells, NK cells and T cells.

## Common mistakes

- **Measuring distances on the map.** Use the principal components for that. The map is for looking.
- **Taking the groups as given.** A group can also hold damaged cells or doublets.
- **Forgetting the seed.** Set it, and write it down, or you can't repeat your own result.

## Exercises

1. How many components hold 90% of the variance of all 50?
2. Which group at resolution 0.8 has the largest share of treated cells, and how large is it?
3. How many groups at resolution 0.8 are needed to hold 90% of the cells of the largest group at 0.4?
