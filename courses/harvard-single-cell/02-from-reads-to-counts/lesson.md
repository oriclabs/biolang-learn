# From reads to a count matrix

**The question.** The sequencer gives you millions of short reads from thousands of cells, all mixed together. How do they become a table that says how much of each gene is in
each cell?

**Why it matters.** Every later step starts from this table. If you know how it was made, you know what can be wrong with it: repeated barcodes, empty droplets, and genes
that are counted too often.

**The goal.** Follow the second lesson of Harvard's single-cell course. It explains the steps in words. Here you carry them out on 26 reads, few enough to check by eye.

## What you will learn

- What a barcode, a UMI and a sample index are for.
- Why you count molecules and not reads.
- What the programs that do this for real, such as Cell Ranger, do inside.

## Data

None. The reads are made up and stand in the program.

## Two kinds of methods

| | Reads from one end of the RNA | Reads from the whole RNA |
|---|---|---|
| Examples | 10x Genomics, Drop-seq, inDrops, CEL-seq2 | Smart-seq |
| Cells | many, more than 10,000 | few, but read deeply |
| Good for | finding cell types, exact counts | different transcripts of a gene, differences between the two copies of a gene |

This course uses 10x Genomics data. In this method, each cell is caught in a droplet together with a bead. The bead writes its own barcode on all RNA of that cell.

## Step: Look at the reads.

Every read tells you four things:

- The **sample index** says which sample it came from.
- The **cell barcode** says which cell. All RNA from one droplet carries the same one.
- The **UMI**, a unique molecular identifier, says which molecule. Each molecule gets a random one before anything is copied.
- The **piece of RNA** says which gene.

In our example, the barcode has 6 bases and the UMI 4. In 10x Genomics data of version 2, as used in this course, they have 16 and 10.

## Step: Repair the barcodes.

The kit has a list of the barcodes it can contain. The sequencer sometimes reads a base wrongly, so a barcode may be missing from the list. If exactly one known barcode is one base away, we take that
one. That saves the fourth read. The barcode `CACACA` is near none of them, so its read is dropped.

## Step: Find the gene.

Real programs compare the piece of RNA with the whole genome or with all transcripts; STAR and Kallisto are two of them. We have three genes and pieces without errors, so
we only look for an equal one. One read fits no gene and is dropped.

## Step: Count molecules, not reads.

Before sequencing, all molecules are copied many times, and some are copied more than others. Reads with the same cell, the same gene and the same UMI are copies of **one**
molecule, so they count once. That leaves 12 molecules of 24 reads.

Two reads of one gene in one cell with different UMIs are two molecules. Both count.

## Step: Build the count matrix.

The table has a row for each gene and a column for each cell. The barcode `AACCGG` appears in both samples, but these are two different cells. That is why the name of the sample is put before the
barcode. You will do the same with the real data.

![Reads and molecules of three genes in four cells](figures/counts.svg)

Look at the first cell. ACTB has 6 reads and ARL1 has 2, so ACTB seems to be three times as active. In molecules, they are equal. The difference came from the copying.

## What happens with real data

- The sequencer writes **BCL** files. A program turns them into **FASTQ** files, which hold the reads as text.
- For 10x Genomics data, **Cell Ranger** does all the steps of this lesson. `alevin`, `umi-tools` and `zUMIs` are others.
- Many barcodes have only a few reads. They come from droplets without a cell, in which some loose RNA was floating, or from dying cells. Lesson 5 removes them.

## Common mistakes

- **Joining samples without renaming the cells.** Two cells with the same barcode become one.
- **Counting reads.** Then you measure how well a molecule was copied.
- **Taking many cells for many replicates.** To say something about people, you need several people in each group.

## Exercises

1. In which cell are there the most reads for each molecule?
2. How many cells would you count if you forgot the sample index?
3. A UMI of 4 bases: how many different ones are there?
