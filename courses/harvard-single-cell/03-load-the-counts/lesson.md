# Load two samples of blood cells

**The question.** The sequencing facility sends you a folder for each sample. How do you get from there to one object that holds all your cells?

**Why it matters.** Most droplets hold no cell, and the same barcode can appear in both samples. Miss either point and every later result is wrong, without any warning.

**The goal.** Follow the third lesson of Harvard's single-cell course: look at the files, read one sample, read both in a loop, and put them together.

## What you will learn

- What the three files of a sample hold.
- How to leave out droplets without a cell.
- How to join samples so that you still know where each cell came from.

## Data

| Folder | What it holds |
|---|---|
| `ctrl_raw_feature_bc_matrix` | untreated cells |
| `stim_raw_feature_bc_matrix` | cells treated with interferon beta |

The blood came from eight people with lupus. The cells of each person were split in two. One half got **interferon beta** for six hours, a signal that the body uses against viruses.
Then the treated cells of all eight people were put together, and so were the untreated ones. So there are two samples.

The study is Kang and others, *Nature Biotechnology* 2018. The cells are white blood cells with one round nucleus, called PBMCs: T cells, B cells, NK cells, monocytes and a few
others. Write down which cell types you expect before you start. It helps you to notice when something is wrong.

## Step: Look at the three files.

- `barcodes.tsv.gz` lists the barcodes, one for each column of the table.
- `features.tsv.gz` lists the genes, one for each row: the identifier, the name, and the kind of measurement.
- `matrix.mtx.gz` holds the counts. Only the counts above zero are written down.

Cell Ranger writes two such folders. The **raw** one has all 737,280 barcodes of the kit. The **filtered** one has only those that Cell Ranger takes for cells. We
use the raw one and decide ourselves, because small or quiet cells can get lost in the filter.

## Step: Read one sample.

A table with 737,280 columns and 33,538 rows has almost 25 billion places. A **sparse matrix** stores only the counts above zero, so it fits into memory.

Most of these barcodes belong to empty droplets. We keep those with at least 100 genes, and 15,688 are left. This is only a rough first step; lesson 5 looks at the
quality of the cells in earnest.

Some genes share a name. `true` in `sc.load` adds `.1` to the second one, as Seurat does.

## Step: Read both samples in a loop.

With two samples you could write the lines twice. With twenty, that is how mistakes happen. A loop does the same steps for every name in a list.

## Step: Put them together.

Now both samples go into one object. The name of the sample is written in front of each barcode, so that no two cells have the same name.

Look at the first and the last cells. The first come from `ctrl` and the last from `stim`, so both samples are there. Each cell has two numbers that you will use often:

- `nCount_RNA`: how many molecules were counted in it.
- `nFeature_RNA`: how many genes were seen in it.

## What this experiment can't tell you

The cells of eight people were mixed, and these files don't say which cell came from whom. So we have **one** sample for each condition, not eight. You can describe what differs between
the two samples. You can't say how sure you are that it would be the same in other people.

## Common mistakes

- **Joining first and naming later.** After the join, nobody can tell two equal barcodes apart.
- **Turning the counts into an ordinary table.** It would need about 200 gigabytes.
- **Trusting the names of genes.** 24 names in this list appear more than once. The identifiers are unique.

## Exercises

1. How many barcodes of the treated sample have at least 100 genes?
2. Which share of all barcodes of the untreated sample is kept?
3. Which sample has more molecules in a typical cell (the median)? Use the cells with at least 100 genes. Is it the one with more cells?
