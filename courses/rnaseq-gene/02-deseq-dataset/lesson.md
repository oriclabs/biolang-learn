# Counts, samples and a design, kept together

**The question.** The airway experiment has counts, eight samples and two things that differ
between them: the donor's cell line and the treatment. How does DESeq2 learn which samples are
compared with which, and what does it need the counts to be?

**Why it matters.** The design decides every comparison that follows. A level renamed in the
wrong order, or a reference level left to chance, silently swaps treated and untreated, and
every fold change has the wrong sign.

**The goal.** The samples named for the model, untreated as the reference, and one object
that holds whole counts, the sample table and the design `~ cell + dex`, made both from the
experiment and from a count matrix.

## What you will learn

- See a factor's levels and why their order matters.
- Rename levels without reordering them, and choose the reference level.
- Turn a design formula into the columns of a design matrix.
- Make DESeq2's object from a SummarizedExperiment or from a matrix and a table.

## Data

The airway experiment summarized to genes, `gse` from the airway data package, as in the
previous lesson: 58,294 genes in eight samples, four cell lines each untreated and treated
with dexamethasone.

## Step: Look at the samples.

The sample table has three columns: the run's name, the donor and the condition. The donor
and the condition are factors: values from a fixed set of levels, kept in an order. R sorts a
factor's levels by name unless told otherwise, so the donors come in the order N052611,
N061011, N080611, N61311; the conditions were set as Untreated, then Dexamethasone.

## Step: Rename the columns.

Shorter names make the design easier to read: `cell` for the donor's cell line, `dex` for the
treatment. The new columns are the old ones under another name.

## Step: Rename the levels.

The levels become `untrt` and `trt`. Renaming gives the levels new names in their current
order. Giving them in another order would not move any sample: it would call the treated
samples untreated.

## Step: Choose the reference level.

The first level is the reference: the coefficient for `dex` measures treated against it. Here
untreated is already first; `relevel` makes sure. Unlike renaming, it changes how the factor
is coded, and so the sign of the comparison.

## Step: Count the reads.

Salmon assigned between 15.7 and 31.9 million fragments to genes in each sample. DESeq2
allows for these differences itself, which is why the counts it is given must never be
normalized first.

## Step: Make the DESeqDataSet.

DESeq2's object is a SummarizedExperiment with two differences. Its counts must be whole
numbers, so Salmon's estimates are rounded; an exact half goes to the even neighbour, as R
rounds (`round(x, {half: "even"})`). And it carries a design. `~ cell + dex` gives five
columns: an intercept for the reference cell line untreated, one for each other cell line, and
`dextrt` for the treatment. Each sample's row says which apply to it. Testing `dextrt`
compares each treated sample with its own cell line's untreated one.

## Step: Start from a count matrix.

Counts from another tool, such as featureCounts, come as a matrix with a table of samples. The
same object is made from the two, as long as the matrix's columns are in the order of the
table's rows: nothing checks that for you beyond the names. Made this way, the counts are the
same as before.

The workflow has three other routes in: tximport's list of matrices, htseq-count's files and
summarizeOverlaps' SummarizedExperiment. Interactions, such as `~ group + treatment +
group:treatment`, test whether the treatment acts differently in each group; a later lesson
uses one for a time course.

## Exercises

1. After rounding, how many genes have no read in any sample?
2. Make N61311 the reference cell line. What are the design's columns now?
