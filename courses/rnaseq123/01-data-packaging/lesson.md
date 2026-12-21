# How are the counts, samples and genes of an experiment kept together?

**The question.** An RNA-seq experiment comes as a file of counts per sample. Before any
analysis, the counts of all samples must stand side by side, each sample must carry what was
done to it, and each gene must carry a name a person can read. How is that put together, and
what goes wrong on the way?

**Why it matters.** Every later step reads these three tables. A sample given the wrong cell
type, or a gene annotated twice, quietly changes every result that follows.

**The goal.** One table of counts for nine samples, a table of the samples with their cell type,
sequencing lane and library size, and a table of the genes with their symbol and chromosome,
one row a gene, in the order of the counts.

## What you will learn

- Read several count files and put their counts side by side, checking that they list the
  same genes in the same order.
- Describe the samples in a table of their own.
- Query an annotation database with SQL, as Bioconductor's annotation packages do.
- Find genes annotated more than once, and keep one row each.

## Data

Counts of 27,179 genes in RNA-seq of sorted mouse mammary cells (Sheridan and others 2015),
GEO series GSE63310: nine of its samples, three each of basal cells, luminal progenitors (LP)
and mature luminal cells (ML), sequenced on three lanes. The genes are annotated from the
databases of org.Mm.eg.db and the UCSC mm10 known genes, the two packages Mus.musculus joins.

## Step: Read in the count data.

GEO keeps one file a sample, each with three columns: the gene's Entrez ID, its length and its
count. The nine files list the same genes in the same order, so their counts can stand side by
side as columns of one table: 27,179 genes in nine samples.

## Step: Organise the sample information.

Each sample is named by its file without the GEO number, so GSM1545535_10_6_5_11.txt becomes
10_6_5_11. The cell type and the lane come from the study's description; the library size is the
sum of a sample's counts, from 20 million reads in JMS9-P8c to 76 million in JMS8-3. The
normalisation factors start at 1: the second lesson computes them.

## Step: Organise the gene annotations.

The symbol of each Entrez ID comes from org.Mm.eg.db's genes and gene_info tables; the
chromosome comes from the transcripts of the UCSC known genes. A gene whose transcripts lie on
several chromosomes gets a row for each, so the 27,179 genes give 27,208 rows: 24 genes are on
more than one chromosome, such as *Ppia* on chromosomes 9 and 11. A gene without transcripts
gets a row with no chromosome, and 1,330 genes have no symbol at all.

## Step: Keep the first chromosome of each gene.

The workflow keeps the first row of each gene, so the gene table again has one row a gene, in
the order of the counts. That choice is simple and loses the other chromosomes; another would be
to join them, as "chr9, chr11".

## Results

BioLang reads the same counts, finds the same 24 genes on more than one chromosome and keeps the
same first chromosome for each as the workflow's R and the Python reference. The workflow's
text, written with the annotation of 2018, counts 28 such genes; today's annotation gives 24.
