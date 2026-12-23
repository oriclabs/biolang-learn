# One object for all of it

**The question.** A single-cell experiment gives a table of counts, facts about each cell, facts about each gene, and
later positions on a map. How do you keep them from getting out of step?

**Why it matters.** Remove a cell from the counts and forget to remove it from the list of cell types, and every cell
after it has the wrong name. Nothing warns you: the program runs, and the result is wrong.

**The goal.** Put the cells of one mouse embryo sample into one object, look into each part, add a column, draw the cells, and
join two samples.

## What you will learn

- What the parts of a single-cell object are, and how they fit together.
- How to read and add facts about cells and genes.
- Why the counts are stored without their zeros.
- What happens to each part when two samples are joined.

## Data

| File | What it holds |
|---|---|
| `counts-5.rds`, `counts-6.rds` | counts of each gene in each cell, for samples 5 and 6 |
| `cells-5.rds`, `cells-6.rds` | facts about each cell |
| `genes.rds` | the identifier and the symbol of each gene |
| `size-factors-5.rds`, `size-factors-6.rds` | how deep each cell was sequenced |
| `reduced-5.rds`, `reduced-6.rds` | the position of each cell on two maps the authors made |

The study behind the data asks what the gene **Tal1** does in a growing mouse. Embryos without it die early, so the authors put
cells into young embryos and got **chimeras**, made of both kinds. The injected cells carry a red protein, tdTomato,
which tells them apart from the cells of the host.

These samples are the study's **control**: the injected cells are normal too. Sample 5 holds the injected cells of one
pool of embryos, 8.5 days old, and sample 6 the host's cells of the same pool. (The course's first episode reads as if the injected cells
had no Tal1. Those are in another set of the package, `Tal1ChimeraData`; this one is `WTChimeraData`.)

In R the package `MouseGastrulationData` downloads these files and builds the object with one call,
`WTChimeraData(samples = 5)`. Here it is built step by step, to show what is in it.

## Step: Put the parts into one object.

| Part | In R | In BioLang | In Python |
|---|---|---|---|
| Counts | `counts(sce)` | `sce.matrix` | `sce.X` |
| Facts about cells | `colData(sce)` | `sce.obs` | `sce.obs` |
| Facts about genes | `rowData(sce)` | `sce.var` | `sce.var` |
| Positions | `reducedDims(sce)` | `sce.obsm` | `sce.obsm` |

The names in BioLang are those of Python's AnnData. **In R each cell is a column; in BioLang and Python each cell is a
row.** That is the first thing to check when you move between them.

The rule that holds it together: row 7 of the counts, row 7 of the facts and row 7 of the positions are the same cell.

## Step: Look at the counts.

The table has 2,411 cells and 29,453 genes, which is 71 million numbers, and 82% of them are 0. A **sparse matrix** stores only the
others with their places. The first cell has counts for 5,418 genes; the highest are of genes every cell needs, such as
`Actb` for its skeleton and `Rpl13` for its ribosomes.

A zero does not mean that the gene is off. Each cell holds only a small sample of its RNA, and genes with few copies are often missed.

## Step: Look at what is known of the cells and genes.

Some columns come from the experiment, such as the barcode, the sample and the pool. Others are results: `stage.mapped` and
`celltype.mapped` were found by comparing each cell with an atlas of normal embryos. Do not mix up the two kinds. All cells
here come from embryos of day 8.5, yet `stage.mapped` says E7.5 for ten of them: they *look like* younger cells.

## Step: Add a column.

The sum of each cell's counts goes into the object as `my_sum`, next to what was there. A fact kept inside the object is
removed with its cell; a fact kept in a list of its own is not. In the same way a column can be added for the genes.

## Step: Draw the cells.

Each dot is a cell, and near dots are cells with similar counts. The position comes from the object: `pca.corrected.E8.5`, 50 numbers
for each cell, of which the first two are drawn. The authors made them from all their samples together.

131 cells have no position. They are the ones that the authors called doublets (two cells in one droplet) or stripped nuclei, and
left off the map. The two groups that stand apart are, left, the cells of the blood and, right, everything else.

## Step: Make an object of your own.

A matrix, the names of the cells and genes, and one column are enough. BioLang checks on request that the parts fit
(`sc_validate_object`); R and Python check when the object is made.

## Step: Put two samples together.

The genes are the same in both, so the cells of sample 6 go under those of sample 5: 2,411 and 1,047 make 3,458 cells. The counts are
kept as they are, and so is the difference between the samples: each cell of sample 6 has 40,400 counts on average, against 32,300 in
sample 5. Joining does not make samples comparable; that takes the steps of later lessons.

Not every part may be joined. Two maps that were made separately have nothing to do with each other, even if the object lets you
put them in one table.

## Common mistakes

- **Keeping lists beside the object.** They go out of step with the first filter.
- **Taking rows for cells in R.** `colSums` gives the total of each cell there, and `rowSums` that of each gene.
- **Turning the counts into a full table.** With zeros written out, this sample needs 570 MB instead of about 150.
- **Reading a mapped cell type as a measurement.** It is a guess made by a program, and a later lesson makes it again.

## Your own data

1. Cell Ranger's output is read with `read_10x_h5`, and an AnnData file with `read_h5ad`; both give an object like this one.
2. Add what you know of the samples (day, treatment, donor, batch) as columns before anything else.
3. Check the names: are the barcodes unique once the samples are joined?
4. Save the object with `write_h5ad`, which Python and R can open.

## Exercises

1. Load sample 6. How many cells does it hold, and how many counts has its first cell?
2. What is the most common cell type of sample 6, and how many cells have it?
