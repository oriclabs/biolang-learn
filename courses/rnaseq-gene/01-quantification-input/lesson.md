# From Salmon's transcripts to a table of genes

**The question.** Salmon has estimated, for each sample, how many reads came from each of
205,870 human transcripts. A study of genes needs one number per gene and sample. How are the
transcripts added up, and what else must travel with the counts?

**Why it matters.** Count models such as DESeq2 need counts that are not normalized, and they
need to know each gene's length when that length changes between samples. Getting this step
wrong quietly spoils every later result.

**The goal.** The counts, abundances and lengths of every gene in two samples, as tximeta makes
them, and the whole airway experiment kept as one object: counts, genes and samples together.

## What you will learn

- Read Salmon's `quant.sf`: each transcript's length, effective length, TPM and reads.
- Map transcripts to genes with the annotation the index was built from (GENCODE 29).
- Add transcripts up per gene the way tximport and tximeta do, lengths included.
- Find the three parts of a SummarizedExperiment: the assays, the genes and the samples.

## Data

The airway study (GEO GSE52778, Himes and others, 2014): smooth muscle cells from the airways
of four donors, each left untreated and treated with dexamethasone, a steroid used against
inflammation, for 18 hours. That is eight samples.

The airway data package holds what this lesson reads: the sample table, Salmon's output for
the first two samples, and the whole experiment already summarized to genes (`gse.rda`). The
files are taken out of the package's archive; it is never installed. The GENCODE 29 annotation
says which gene each transcript belongs to and where it lies.

## Step: Find the files.

Every project starts with a table of its samples: one row per sample, with what was done to
it and where its files are. Here the table has the cell line (the donor), the treatment
(`dex`) and the run accession. Salmon writes one folder per sample; this lesson uses the first
two, one untreated and one treated sample of donor N61311.

## Step: Read the transcripts.

`quant.sf` has a row per transcript. `Length` is the transcript's length; `EffectiveLength`
is the length a read could start in, corrected for the fragment lengths and, with
`--gcBias`, for GC content; `TPM` is the share of transcripts; `NumReads` is the number of
reads Salmon estimates came from it. The estimates need not be whole numbers: a read that
fits two transcripts is shared between them.

## Step: Find each transcript's gene.

tximeta recognises the index Salmon used from a checksum in `meta_info.json` and fetches the
matching annotation, here GENCODE release 29. The annotation's transcript lines give each
transcript its gene and its place on the genome. Every transcript Salmon quantified has a gene.

## Step: Add them up per gene.

A gene's reads and TPM are the sums over its transcripts. Its length is the average of its
transcripts' effective lengths, weighted by how much of each was there (its TPM), so the
length follows the transcripts a sample actually used. A gene with no TPM in a sample takes
its mean length in the samples where it has some; with none anywhere, the mean of its
transcripts' mean lengths. DESeq2 uses these lengths as offsets, so that a change of isoform is
not mistaken for a change of expression.

## Step: Where each gene lies.

A gene's place is the span of its transcripts: the first start to the last end, on one
chromosome and strand.

## Step: The whole experiment.

The airway package keeps all eight samples, made in the same way, as `gse`. The samples
have from 15.7 to 31.9 million reads: the reason their counts must not be compared directly,
and why a count model corrects for depth itself.

## Step: The parts of a SummarizedExperiment.

A SummarizedExperiment keeps three things that belong together. The **assays** are matrices
with a row per gene and a column per sample: here `counts`, `abundance` (TPM) and `length`.
The **rowRanges** say where each gene lies, and **seqinfo** describes the chromosomes, among
them the circular mitochondrial one. The **colData** has a row per sample: its donor and its
treatment. The first row of colData is the first column of the assays, so any change of
order must be made to both at once, which the object does for you.

Other tools make the same starting point: tximport (a list of matrices), htseq-count (a file
per sample), featureCounts (a matrix), and summarizeOverlaps (a SummarizedExperiment). DESeq2
has an import function for each. From here the counts can go to DESeq2, edgeR, limma-voom or
other methods; the next lessons use DESeq2's model.

## Exercises

1. How many of the 58,294 genes of `gse` have no read in any of the eight samples?
2. Which sample has the most reads, and how many (to the nearest whole read)?
