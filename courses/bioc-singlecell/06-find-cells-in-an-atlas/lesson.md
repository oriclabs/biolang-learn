# Find cells in an atlas

**The question.** Others have measured millions of human cells already. How do you find the ones you need, and get only those?

**Why it matters.** Public cells can serve as a reference, as healthy controls, or to test an idea before you pay for an experiment.

**The goal.** Ask a table of 50,151 cells which ones are a certain type of T cell from the lung, and fetch the counts of just these.

## What you will learn

- Which public sources of single cells there are.
- Ask a table of cells questions before you download any counts.
- Fetch the counts of the chosen cells and join them.
- Notice when "counts" are not counts.

## Data

| File | What it holds |
|---|---|
| `metadata.parquet` | 50,151 cells of the atlas and 36 facts about each: a small sample of the full table |
| ten files ending in `.h5ad` | the counts of the cells, one file for each group of cells |

### Where public cells live

- The **Human Cell Atlas** (https://www.humancellatlas.org) maps the cells of the healthy human body.
- **CELLxGENE** (https://cellxgene.cziscience.com) collects published studies in one format. Its **Census** answers questions across all of them.
- **cellNexus** (https://cellnexus.org) takes the human cells of CELLxGENE, names their types again in one common way and adds quality values. The course uses it, and so does this lesson.

## Step: Look at the table of cells.

Each row is a cell, and each column a fact: its study, its tissue, the age of the person in days, its type. The file has the format **Parquet**,
which stores one column after another. So a program can read a few columns of a big table without the rest.

This table takes less than 1 MB. The full one describes millions of cells. Ask first, download later.

## Step: Count what is there.

How many studies does each tissue have? Here a study counts once, no matter how many cells it has. So first keep each pair of tissue and study
once, then count.

Blood comes first with 10 studies. Counted by cells, the respiratory system leads with 36,611 of the 50,151. The two answers tell different things: many cells from one study are
still one study.

The origins of the people are uneven too: 25 studies with European people and 7 with African ones. "Hispanic/Latin American" and "Hispanic or Latin American" are one
group under two names. Even tidy public tables need a look before you count.

## Step: Choose cells.

Two conditions: the type is `cd4 tcm`, memory T cells that travel through the lymph nodes, and the tissue is the respiratory system. 2,415 cells fit. They lie in ten files.

## Step: Fetch their counts.

Each file is read, only the wanted cells are kept, and the pieces are joined. That is what cellNexus does behind one command.

Joining needs care. The pieces must have the same genes in the same order, and this is checked. Names of cells repeat between
files, so the name of the file is put in front.

## Step: Look at one gene.

`ENSG00000085265` is *FCN1*, a gene of monocytes. T cells should not use it, and only 20 of the 2,415 cells show it. These few may be
wrongly named cells, or droplets that caught some RNA from outside.

The values are given **per million**: the count of the gene, divided by all counts of the cell, times a million.

## Step: Check what you got.

The file calls them counts, but the totals of the cells are not whole numbers. In nine files a cell has about 7,500, in the tenth about 11.

These counts were already scaled by the authors of the atlas. In most cells, all values are whole multiples of one number: the counts were
divided by a different number in each cell. Values per million are not harmed by this. But the tests of lesson 4 need real counts, and would be wrong here.

At the end the cells are saved in one `.h5ad` file.

## Step: Ask for a rare group.

First remove empty droplets, dead cells and doublets, with the marks that cellNexus gives. 45,653 cells remain. Then ask for CD4 T cells
from the respiratory system of East Asian people: 118 cells. Each condition is reasonable, but together they leave little. Check the number of people behind the cells as well.

## Common mistakes

- **Downloading everything first.** The table of cells answers most questions.
- **Counting cells where studies or people count.** 2,415 cells here come from one atlas.
- **Trusting the word "counts".** Look at a few values and at the totals.
- **Mixing types named by different people.** Use names given in one common way.

## Your own data

1. Write down tissue, type of cell and condition before you search.
2. Count studies and people, not only cells.
3. Note the version of the source. The newest cellNexus has another table, without the column of tissues used here.
4. Read the study behind the cells and cite it.

## Exercises

1. Which type of cell in which tissue has the most cells in the table? How many?
2. Which tissue has the most different types of cells? How many types?
