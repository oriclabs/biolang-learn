# What do the records of the Ara-3 clones say?

**The question.** In the E. coli long-term evolution experiment, twelve populations have grown
in the same glucose medium since 1988, and a sample of each is frozen every 500 generations.
One of them, Ara-3, learnt to use the citrate in the medium after about 31,000 generations.
What does the course's table of the Ara-3 clones say about them, and which three does the
course go on to sequence-analyse?

**Why it matters.** Every analysis starts from what is known about the samples: when each
was taken, how it was sequenced, and what was already found. The table decides which
samples to compare and what to expect from them.

**The goal.** Read the table, answer the course's four questions about it, and pick out the
three clones the rest of the course works with.

## What you will learn

- What the columns of a sample table say: strain, generation, mutator and citrate status, and
  how each clone was sequenced.
- How to count the rows and columns of a table, its distinct values, and the rows that pass a
  test.
- How to keep a few rows by their names and put them in order.

## Data

The course's table of 62 Ara-3 clones, put together from the studies that sequenced them.

| File | What it holds |
|---|---|
| `Ecoli_metadata_composite.csv` | one row a clone: its `strain` name, the `generation` it was frozen at, its `clade`, the `reference` that sequenced it, its `population`, `mutator` and citrate (`cit`) status, the sequencing `facility`, the SRA `run`, the `read_type`, `read_length` and `sequencing_depth` |

## Step: Read the metadata.

62 rows, one a clone, and 12 columns. Some cells are empty: the clade of 14 clones, the
mutator status of 8 and the sequencing depth of 40, these counts with the ancestor REL606A,
whose row has only its name, generation and clade. "None" in the `mutator`
column is a value, no raised mutation rate, not a missing one.

## Step: How many generations are there?

25 distinct generations, from the ancestor at generation 0 to 50,000. Counting the rows of
each generation shows where the studies looked hardest: 28 of the 62 clones are from
generations 27,000 to 34,000, around the time the citrate users appeared.

## Step: How many clones use citrate, and how many are mutators?

10 clones use citrate (`cit` is "plus") and 6 are mutators. A mutator has lost part of its DNA
repair, so it gains mutations many times faster than its ancestor.

## Step: Which three clones does the course work with?

The course follows Ara-3 through three clones sequenced by Tenaillon and others (2016), all
with paired 150-base reads: REL2181A from generation 5,000 (run SRR2589044), REL7179B from
15,000 (SRR2584863) and REL11365 from 50,000 (SRR2584866). Only the last is a mutator, and it
was sequenced deepest, at about 138 reads a base against 60 and 88.

## Step: Save the results.

The number of clones of each generation, and the three clones with their generation, status
and sequencing.

## Common mistakes

- **Reading "None" as missing.** pandas does by default; in this table it is a mutator
  status. Only the empty cells are missing.
- **Sorting generations as text.** As text, 10000 comes before 500. Sort them as numbers.
- **Counting "plus" in the wrong column.** `mutator` and `cit` both use "plus"; the question
  says which one.

## Your own data

1. Keep one table of your samples, one row each, with how and when each was sequenced.
2. Count the values of each column to find typing mistakes and empty cells.
3. Pick the samples of an analysis by their names, not by their row numbers.

## Exercises

1. How many clones were sequenced as paired-end reads?
2. Which clone is the first that uses citrate, and from which generation is it?

## Results

BioLang, its SDKs, base R and pandas print the same answers and write the same tables: 25 generations,
62 rows and 12 columns, 10 citrate users and 6 mutators, as the course's own solution says.
