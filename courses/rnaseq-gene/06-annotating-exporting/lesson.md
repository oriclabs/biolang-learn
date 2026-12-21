# Which genes are these, and where do they lie?

**The question.** The results so far name each gene by its Ensembl ID, such as
ENSG00000189221.9. Which genes are they, and what lies around the gene that changes most
surely?

**Why it matters.** Gene symbols such as MAOA are what papers, databases and colleagues use. A
table someone can open in a spreadsheet is how results leave the analysis. And a gene's
neighbours show whether a change belongs to one gene or to a whole stretch of the genome.

**The goal.** Each gene's symbol and Entrez ID, the 100 genes with the smallest p-values saved
as a CSV file, and the changes of the genes within a million bases of the top gene drawn under
the genome's coordinates.

## What you will learn

- Map Ensembl IDs to gene symbols and Entrez IDs with Bioconductor's org.Hs.eg.db.
- Decide what to do when an ID has several matches, or none.
- Save results for a spreadsheet.
- Find the genes in a stretch of the genome, and draw their changes as genome tracks.

## Data

The airway experiment summarized to genes, fitted and tested as in the earlier lessons, with
each gene's chromosome, start, end and strand, which tximeta stored with the counts. The gene
names come from org.Hs.eg.db 3.22.0, Bioconductor's annotation of human genes: a SQLite
database inside the package, built from NCBI's and Ensembl's tables.

## Step: Name the genes.

org.Hs.eg.db links identifiers through an internal number per gene: its `ensembl` table gives
the Ensembl IDs of each gene, `gene_info` its symbol and name, `genes` its Entrez ID. The
Ensembl IDs in the results carry a version after the dot (`.9`), which the database does not
use, so the first 15 characters are the key.

An Ensembl ID can belong to more than one Entrez gene. R's mapIds() then needs a rule:
`multiVals = "first"` keeps the first match, in the order the database's table lists them. The
SQL here does the same, with SQLite's `MIN(rowid)`, which takes the other columns from the row
it picks. 14,570 of the 16,637 genes get a symbol; the database links the others' Ensembl IDs
to no gene, and they keep only their Ensembl ID.

Sorted by p-value, the top of the list now reads as genes: MAOA, DUSP1, SAMHD1, SPARCL1,
SERPINA3 and GPX3; DUSP1 is one of the best-known genes glucocorticoids switch on.

## Step: Save the results.

`write_csv` saves the 100 genes with the smallest p-values, with their names, as a file a
spreadsheet opens. Spreadsheets turn some gene symbols into dates (SEPT9 and MARCH1, since
renamed SEPTIN9 and MARCHF1 for that reason), which is one reason to keep the Ensembl ID too.

## Step: Plot the changes along the genome.

The plot uses the shrunken changes of the last lesson, which are large only where the counts
support them. Around MAOA, on chromosome X, a window of a million bases on either side holds
four tested genes. Each is named by its symbol, unless it has none or another gene in the window
already has it, in which case its Ensembl ID is used.

`track_plot` stacks tracks over one coordinate axis, as Bioconductor's Gviz does; here three:
the genome's position in millions of bases, the shrunken change of each gene as a bar from 0,
and the genes as arrows pointing along their strand, pink when their adjusted p-value is below
0.05. MAOA rises by about 10 times; its neighbour MAOB, which makes the related enzyme
monoamine oxidase B, rises by about 2 times; EFHC2 and FUNDC1 barely change.

## Exercises

1. Of the genes with an adjusted p-value below 0.1, how many have no gene symbol, and how many
   of those go up with dexamethasone?
2. Within 500,000 bases of DUSP1 on either side, how many genes were tested, and which of them
   has the smallest adjusted p-value after DUSP1 itself?
