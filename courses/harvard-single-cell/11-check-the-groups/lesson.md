# Check the groups

**The question.** Lesson 10 gave you 16 groups of cells. Is each of them a type of cell, or something else?

**Why it matters.** A program groups whatever is alike. Cells can be alike because they are the same type, but also because they came from the same sample, were dividing, or were damaged. You find out before you give a group a name.

**The goal.** Follow the eleventh lesson of Harvard's single-cell course: look for groups made by the sample, the cell cycle or poor quality, then use known genes to recognise some of the cell types.

## What you will learn

- How to see whether a group comes from one sample or one phase.
- How to tell which principal component sets a group apart.
- How to read a map, a violin plot and a dot plot of a gene.
- How to name a group from genes that are already known.

## Data

| File | What it holds |
|---|---|
| `seurat_integrated.rds` | the course's own result of lessons 9 and 10: 29,629 cells with their counts, components, map and groups |

Groups differ a little from run to run, so the course hands out its own. Everybody then sees the same 16 groups. The file is a Seurat object of 2.25 GB, and `sc.load_seurat` opens it without R. You need about 8 GB of free memory.

## Step: Look at each sample.

![The map, a panel for each sample](figures/map_by_sample.png)

Every group appears in both samples. The counts say the same:

![Cells in each group](figures/cells_per_group.png)

Groups 2 and 4 stand out. Group 2 is mostly untreated cells and group 4 mostly treated ones:

![Share of each sample](figures/share_per_group.png)

They lie side by side on the map, so they may be one cell type that reacts strongly to the treatment. Keep that in mind for the last steps.

## Step: Look at the cell cycle.

![The map, a panel for each phase](figures/map_by_phase.png)

The three panels look alike. No group consists of dividing cells only, so the cell cycle doesn't have to be removed.

## Step: Look at the quality of the cells.

![Five measures on the map](figures/metrics.png)

Blue is high. The monocytes on the left and groups 13 and 16 have more genes and molecules. This can be real: some types of cell simply hold more RNA. The box plot shows it group by group:

![Genes seen in each group](figures/genes_per_group.png)

Be suspicious when a group has *few* genes and a *large* mitochondrial share, because that is what damaged cells look like. Group 8 has the largest share here, with a median of 3.6%, which is still low.

## Step: Look at the components.

The groups were made from the principal components, so each group should stand out in at least one of them:

![The first 16 components on the map](figures/components.png)

Take `PC_2`:

![PC_2 on the map](figures/component_2.png)

It is high in groups 7, 11 and 14, and low in 9 and 12. The table of genes explains why: upwards weigh `CD74`, `IGHM` and `CD79A`, which are genes of B cells, and downwards `GNLY` and `NKG7`, which are genes of NK cells.

## Step: Look at known genes.

The course looks for these types of cell:

| Cell type | Genes |
|---|---|
| CD14+ monocytes | `CD14`, `LYZ` |
| FCGR3A+ monocytes | `FCGR3A`, `MS4A7` |
| Macrophages | `MARCO`, `ITGAM`, `ADGRE1` |
| Conventional dendritic cells | `FCER1A`, `CST3` |
| Plasmacytoid dendritic cells | `IL3RA`, `GZMB`, `SERPINF1`, `ITM2C` |

The joined values of lesson 9 are made for grouping. To look at a gene, go back to the counts and normalize them, which `sc.normalize` does.

![The groups](figures/map.png)

![CD14 and LYZ](figures/cd14.png)

`CD14` and `LYZ` are both high in groups 2 and 4. Groups 10 and 13 show `LYZ` too, but little `CD14`, so they are something else.

![FCGR3A and MS4A7](figures/fcgr3a.png)

Group 10 has both of these: FCGR3A+ monocytes.

![Macrophage genes on the map](figures/macrophages.png)

![Macrophage genes in each group](figures/macrophages_violin.png)

No group shows all three genes clearly. There are no macrophages here.

![FCER1A and CST3](figures/conventional.png)

![FCER1A and CST3 in each group](figures/conventional_violin.png)

`CST3` is high in all monocytes, so it can't decide alone. `FCER1A` is found almost only in group 13: conventional dendritic cells.

![Four genes of plasmacytoid dendritic cells](figures/plasmacytoid.png)

Only the small group 16 has all four: plasmacytoid dendritic cells.

## Step: Draw all of them at once.

![All known genes and all groups](figures/dots.png)

A dot stands for one gene in one group. A large dot means that many cells show the gene, and blue means that they show it strongly. Look for a group in which all genes of a set are large and blue.

**Mind the small blue dots.** The colour compares the groups with each other, gene by gene. A gene that hardly any cell shows still gets a bluest dot somewhere: `ITGAM` is strongest in group 2, but only 2% of its cells show it.

## What the groups are so far

| Group | Cell type |
|---|---|
| 2, 4 | CD14+ monocytes, mostly untreated in 2 and treated in 4 |
| 10 | FCGR3A+ monocytes |
| 13 | conventional dendritic cells |
| 16 | plasmacytoid dendritic cells |

You name three more types in the exercises. Lesson 13 looks for genes without knowing them beforehand.

## Common mistakes

- **Naming a group from one gene.** `GZMB` is high in group 16, but also in NK cells. Ask for the whole set.
- **Removing a group because it differs.** First ask whether its quality is poor, or whether it is just another type of cell.
- **Reading only the colour of a dot plot.** Look at the size as well.

## Exercises

1. B cells show `CD79A` and `MS4A1`. In which groups is each gene seen in more than 20% of the cells?
2. NK cells show `GNLY` and `NKG7`. In which groups is each gene seen in more than 80% of the cells?
3. Megakaryocytes show `PPBP`. In which group is it seen in more than 80% of the cells?
