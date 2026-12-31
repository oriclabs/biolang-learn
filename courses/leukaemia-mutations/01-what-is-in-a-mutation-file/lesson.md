# What is in a mutation file?

**The question.** You are given the mutations of 193 tumours in one table. What does it say?

**Why it matters.** Every study of tumours starts from such a table. Before any test you should know how many mutations a patient has, which kinds
there are, and which genes stand out. That is also how you notice that something is wrong with the data.

**The goal.** Count the variants by kind, patient and gene, and look at the bases that were exchanged.

## What you will learn

- Which variants change a protein.
- How to read an oncoplot, the grid of genes and patients.
- What the exchanged bases say about how a tumour came about.

## Data

Mutations of 193 patients with **acute myeloid leukaemia**, a cancer of the blood, from The Cancer Genome Atlas. The file is in the MAF format:
a table with a row for each variant. It holds only variants of the tumour, not those a patient was born with. The lessons follow the [guide of maftools](https://bioconductor.org/packages/release/bioc/vignettes/maftools/inst/doc/maftools.html),
a widely used R package for the mutations of tumours, and compare the numbers it prints with ours.

## Step: What does the file hold?

There are 2,207 variants. 475 do not change a protein: most of them are **silent**, since several codes stand for the same building block. They are set aside.
1,732 remain.

## Step: Which kinds of changes are there?

Most are **missense** variants, which exchange one building block for another. The others are fewer but often worse. A nonsense variant ends the protein early,
and a frame shift garbles everything behind it.

The mean is taken over all patients, also those who have none.

## Step: How many does each patient have?

Half of the patients have 9 or fewer. That is very little. Tumours of the skin or the lung often have hundreds, because sunlight and smoke cause mutations.

## Step: Which genes are changed most often?

*FLT3* is changed in 27 percent of the patients, and *DNMT3A* in 25. Counting patients is better than counting variants, because
one patient may have several in the same gene.

In the **oncoplot** each column is a patient and each row a gene. 141 of the 193 patients have at least one of these ten genes changed.

## Step: Which bases are exchanged?

DNA has two strands, so C to T on one is G to A on the other. By custom both are written as C to T, which leaves six kinds.

62 percent are C to T. Much of this happens by itself over the years, as C slowly turns into T in every cell.

## Step: Which cells carry the change?

If all cells of a sample had the variant on one of their two chromosomes, half of the reads would show it. *DNMT3A* is close, at 44 percent, so nearly all leukaemia cells have it. *NRAS* is at 27 percent:
probably only a part of the cells does.

Look at the numbers of variants in the table, too. For *NPM1* only 2 of 34 variants have a value, so its box says nothing.

## Step: Are these the numbers of the maftools guide?

## Exercises

1. In how many patients is *TP53* changed?
2. Which patient has the most variants that change a protein, and how many?
3. How many genes are changed in one patient only?

## Common mistakes

- **Taking a frequent gene for an important one.** Very long genes such as *TTN* collect mutations by chance.
- **Leaving out patients without a mutation.** They belong to the mean and to every percentage.
- **Comparing counts of two studies.** They may have read different parts of the genome.
