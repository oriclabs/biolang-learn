# Do you need single cells?

**The question.** You can measure the RNA of a piece of tissue as a whole, or cell by cell. The second costs more and is harder to analyse. When is it worth it?

**Why it matters.** An average can hide the very thing you look for. But single cells bring problems of their own: most genes read zero in most cells, and a badly planned
experiment can't be repaired later.

**The goal.** Follow the opening lesson of Harvard's single-cell course. Three small calculations show what it explains: what averaging hides, how often a gene is missed,
and what a batch does.

## What you will learn

- What bulk RNA-seq can't show you.
- Why a zero doesn't mean that a gene is off.
- Which plan lets you tell a treatment from a batch.

## Data

None. The numbers in this lesson are made up, so that you know the truth behind them. From the third lesson on you work with about 30,000 real blood cells.

## Step: Average the cells away.

Here are 60 cells of three types. In every type, gene B goes down when gene A goes up.

![Two genes in 60 cells of three types](figures/types.svg)

Take all cells together and you find the opposite: a correlation of 0.90, so the genes seem to rise together. Within each type it is −0.97. Both numbers are right. Only the
second one says something about how the genes behave inside a cell.

**Bulk RNA-seq** measures the average of all cells in a tube. It can't tell you whether a gene changed in every cell, or whether one kind of cell became more common.

## When to use which

| Take single cells to | Take bulk to |
|---|---|
| find which cell types are in a tissue, also rare or new ones | compare conditions in one kind of cell |
| see which cell type answers to a treatment | get many replicates for the same money |
| follow cells while they change into another type | measure genes with few molecules well |

A smaller question often needs only a bulk experiment, or bulk RNA-seq of cells sorted by type.

## Step: See how often a gene is missed.

A cell holds only a few molecules of most genes, and the method catches only 10% to 50% of them. If it catches 10%, a gene with 10 molecules in the cell is missed 35% of
the time. With 50 molecules, that is 0.5%.

![The chance to see no molecule of a gene](figures/missed.svg)

So a zero has two meanings: the gene is off, or we didn't catch it. This is why you never judge a cell by one gene. You compare groups of similar cells instead.

You may read that such data are "zero-inflated", that they hold more zeros than chance explains. For the droplet methods used today, chance alone explains most of them.

## Cells also differ for other reasons

Some differences between cells are real, but not what you asked about:

- **Bursts.** Genes switch on and off, so two equal cells can differ at the moment you take them.
- **Cell cycle.** A dividing cell uses other genes than a resting one.
- **Surroundings.** Cells answer to their neighbours.
- **States without borders.** Some cells don't fall into types, but lie somewhere along a line.

Others come from the laboratory: some cells give more molecules than others, some were dying, and some genes are copied more easily.

## Step: Look for batches.

A **batch** is a group of samples handled together. Ask yourself: were all samples prepared on the same day, by the same person, with the same reagents, in the same place?
If one answer is no, you have batches.

The table shows two plans for four control and four treated samples, prepared on two days. In the bad plan, all controls come first. A gene that differs may differ because of
the treatment or because of the day, and nobody can tell which. In the good plan, both days hold both groups, so you can compare within a day.

If you can't avoid batches, spread every group over all of them, and write the batch down.

## Advice for your experiment

- Don't start with single cells unless your question needs them.
- Talk to the people who will prepare and analyse the samples before you begin.
- Take real replicates: different animals or people. Many cells of one person are still one person.
- Handle all samples in the same way, and as quickly as you can.
- Aim for few dead cells and little loose RNA, even if that means fewer cells.

## Common mistakes

- **Counting cells as replicates.** 5,000 cells of one patient tell you about one patient.
- **Reading a zero as "off".** See the second calculation.
- **Hoping that software removes the batch.** It can, but not when the batch and the treatment are the same thing.

## Exercises

1. The method catches 30% of the molecules. How many molecules must a gene have so that it is missed less than 10% of the time?
2. In which cell types is gene A above 20 in every cell?
3. You have four patients with cells before and after a treatment. All "before" samples were run in March and all "after" samples in June. Can you tell the treatment from the
   month?
