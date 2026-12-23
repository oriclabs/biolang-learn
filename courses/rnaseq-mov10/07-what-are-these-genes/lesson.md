# What are these genes?

**The question.** The counts name each gene by its symbol, such as MOV10. What is the same gene
called in the databases that know what it does?

**Why it matters.** The next steps ask databases which processes and pathways the genes belong
to. Some databases know genes by Ensembl identifiers, others by Entrez identifiers. Every gene
that is lost on the way is missing from the answer, without a warning.

**The goal.** One table with an Ensembl identifier, a kind and an Entrez identifier for each
gene of the experiment, and a count of the genes that were lost, and why.

## What you will learn

- Read genes and transcripts from an annotation file.
- Choose an annotation that fits the genome of your counts.
- Deal with names that match several identifiers, and with names that match none.

## Data

| File | What it has |
|---|---|
| GSE50499_GEO_Ceman_counts.txt.gz | the counts of the first lesson; only the gene names are used |
| Homo_sapiens.GRCh37.75.gtf.gz | every gene and transcript of Ensembl release 75, 39 MB |
| Homo_sapiens.GRCh38.115.entrez.tsv.gz | the Entrez identifiers of Ensembl's genes, release 115 |

An **Ensembl identifier** such as ENSG00000155363 and an **Entrez identifier** such as 4343 both
stand for one gene, here MOV10. A symbol is easier to read, but symbols are renamed.

The course asks AnnotationHub for its newest release. That gives other numbers every few
months, so this lesson names the releases.

## Step: Read the annotation of the same genome.

Genes get new names and places when a genome is built anew. The study aligned its reads to the
build hg19, which Ensembl calls GRCh37, and release 75 was Ensembl's last for it. It has 63,677
genes, but only 56,638 names: some names stand for several genes.

## Step: Look up our genes.

Of the 23,368 names in the counts, 20,869 are in the annotation. The other 2,499 are mostly
names given in other years or by other databases. ACCN1, for example, is a retired symbol, and
about half of the 2,499 begin with LOC, NCBI's mark for a gene without a real name.

They are a tenth of the names, but hold only 3% of the reads: most are genes that are hardly read.

## Step: Give each gene one identifier.

1,450 names match several identifiers. Most of these are the same gene again, on **alternative
sequences**: other versions of a stretch of the genome, kept beside the chromosomes. Without
them, 174 names still match several.

For these the first one is kept, as the course does. That is a choice, not knowledge: note how
often you make it.

## Step: See what kinds of gene they are.

18,332 of the 20,850 genes code for a protein. The rest are small RNAs, pseudogenes and long RNAs
that code for none. Databases of pathways know little about those.

## Step: Add the Entrez identifiers.

212 genes have several Entrez identifiers, and the first is kept again. 1,432 have none, and 507
of those code for a protein.

One of them is TXNIP, among the surest genes of the experiment. It does have an Entrez identifier. The
newer genome build made a new entry for it, ENSG00000265972, and our old identifier
is not in the newer file. So the two releases, not biology, lost the gene. This is what the
advice to use one build for everything is about.

It goes wrong in the other direction too: 33 Entrez identifiers are shared by two or more of our genes.

## Step: List the transcripts of each gene.

A gene can be read in several versions, its **transcripts**: MOV10 has 18 here. Programs such as
Salmon count transcripts, and this table, often called tx2gene, adds them up by gene.

## Step: Save the results.

The annotated genes are what the next lesson starts from. The names that were not found are
saved too, so that you can look at them.

## Common mistakes

- **Taking the newest annotation for old counts.** Use the release that belongs to the genome
  the reads were aligned to.
- **Not counting what is lost.** A lookup that finds nothing gives an empty cell, not an error.
  Check the genes you care about by name.
- **Letting one gene become several rows.** Joining a table with several matches per gene
  repeats its counts and p-values.
- **Opening the table in a spreadsheet.** Excel turns symbols such as SEPT2 and MARCH1 into dates.

## Your own data

1. Find out which genome build and annotation your counts were made with, and write them down.
2. If you can, keep Ensembl identifiers from the start, and add symbols only for reading.
3. Look up the ten surest genes by hand. If one is missing, find out why.

## Exercises

1. How many of the names that were not found begin with LOC?
2. Look up the Entrez identifier of TXNIP by its old and by its new Ensembl identifier.
