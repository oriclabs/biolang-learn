# Gene set enrichment: which kinds of genes change

**The question.** A test for changed genes gives a list of hundreds of genes. What do they have
in common? Gene sets group genes by what is known about them: where they lie, which process
they take part in, which pathway they belong to. Are the changed genes found in some sets more
often than chance would give?

**Why it matters.** A list of 1,134 gene names says little. "Leukocyte migration and chemotaxis
are over-represented" says what is happening in the tissue. The answer depends on the gene
sets, on the background the genes are drawn from, and on how the p-values are adjusted.

**The goal.** Follow the course's "Gene set enrichment analysis" episode step by step, with the
cerebellum samples of GSE96870 (Blackmore and others, 2017): female and male mice, before and 4
and 8 days after influenza infection.

## What you will learn

- How a 2 x 2 table and Fisher's exact test ask whether a list holds more of a set than chance.
- Why the hypergeometric distribution gives the same p-value.
- Where gene sets come from: Gene Ontology, KEGG and MSigDB, read from their own files and
  services.
- How clusterProfiler's over-representation test works, rule by rule, and how the universe
  changes its answer.
- How to draw the results: bar and dot plots, enrichment, z-scores, and up and down apart.

## Data

| File | What it holds |
|---|---|
| `GSE96870_counts_cerebellum.csv` | Reads counted for 41,786 genes in the 22 cerebellum samples |
| `GSE96870_coldata_cerebellum.csv` | The 22 samples: sex, day, infection and mouse |
| `GSE96870_rowranges.tsv` | The genes: place, Entrez ID and kind |
| `mh.all.v2025.1.Mm.symbols.gmt` | MSigDB's 50 hallmark gene sets of mouse |
| `org.Hs.eg.db_3.22.0.tar.gz` | Bioconductor's human gene annotation, a SQLite file inside |
| `org.Mm.eg.db_3.22.0.tar.gz` | Bioconductor's mouse gene annotation, a SQLite file inside |
| `GO.db_3.22.0.tar.gz` | The Gene Ontology's terms and names, a SQLite file inside |

KEGG's pathways come from its REST service at the time you run the lesson, as the course's
`enrichKEGG` takes them.

## Step: Read the data and find the genes that change.

The course keeps the genes that code for proteins (21,198 of them) and fits `~ sex + time`.
Comparing males with females, 54 genes have an adjusted p below 0.05.

## Step: The genes on X and Y.

1,134 genes lie on the X or Y chromosome. The Venn diagram shows 13 of them among the 54
genes that change between the sexes.

## Step: Fisher's exact test.

The 2 x 2 table splits all 21,198 genes into changed or not, and on X or Y or not: 13 and 41
changed, 1,121 and 20,023 not. Fisher's test of more overlap than chance (one side, greater)
gives p = 3.906e-06, with an odds ratio of 5.66. Turning the table gives the same p-value.

## Step: The hypergeometric distribution.

The same question as a draw: 21,198 genes, 54 of them red. Draw the 1,134 genes on X and Y and
count the red ones. The chance of 13 or more is the upper tail of the hypergeometric
distribution, 3.906e-06 again, which is Fisher's one-sided p.

## Step: Gene sets as a list and as a table.

A gene set collection can be held as a list of sets, or as a table with a row for each gene of
each set. Each turns into the other.

## Step: Gene Ontology gene sets.

org.Hs.eg.db is a SQLite file. Its `go_bp` table holds each gene's own Biological Process
terms (34,775 term and evidence pairs), and `go_bp_all` adds every term above them, so a gene
of "chemotaxis" is also a gene of "taxis". The course makes a set for each term and evidence, 34,775 of them; they are 12,285 terms.

## Step: KEGG gene sets.

KEGG's REST service links each human gene to its pathways and names each pathway: 374 human
pathways today.

## Step: MSigDB gene sets: the hallmark collection of mouse.

The course reads MSigDB through the msigdb package (version 7.4). This lesson reads MSigDB's
own file of the 50 hallmark sets of mouse (release 2025.1), which gives the same kind of sets
with today's gene symbols.

## Step: The genes that change between day 0 and day 8.

Adjusted p below 0.05 and at least 1.5 times up or down: 1,134 genes.

## Step: GO enrichment.

clusterProfiler's `enrichGO` tests every Biological Process term with 10 to 500 genes that
holds a gene of the list. The background is every gene with a BP term (25,730), and only the
954 genes of the list known to GO count. 5,071 terms are tested and 623 pass the cut-offs
(adjusted p below 0.05 and q below 0.2). Leukocyte migration and chemotaxis come first.

## Step: KEGG pathway enrichment.

KEGG knows mouse genes by their Entrez IDs: 1,012 of the genes have one, and 468 of those
are in a pathway. Arachidonic and linoleic acid metabolism come first.

## Step: MSigDB enrichment.

`enricher` takes the genes of the sets as its background: 4,291 genes, 278 of the list among
them. Myogenesis, complement and coagulation come first.

## Step: Your own ORA.

The course writes its own test: the hypergeometric upper tail of each set and BH. The universe
is its choice: the genes of the hallmark sets (4,291), the protein-coding genes (21,198), or
every mouse gene (111,972). The larger the universe, the smaller the p-values: genes that
could never have been found count as not found.

## Step: Visualization.

enrichplot's bar plot shows the genes found of the 20 terms with the lowest adjusted p-values,
coloured by adjusted p. Its dot plot places them by the share of the list they hold, with size
for genes found. The course then computes each term's share of genes found (DE_Ratio), its log
enrichment and its hypergeometric z-score, and draws them.

## Step: Up and down separately.

Testing the genes up by day 8 (656) and down (478) apart: interferon-beta and immune responses
go up; myelination and cholesterol synthesis go down. Together they would blur.

## Common mistakes

- **The wrong universe.** A universe of every gene in the genome makes almost any set look
  enriched. Use the genes that could have been found: the ones tested.
- **A two-sided test.** The question is "more than chance", so the test is one-sided.
- **Reading many terms as many findings.** GO terms overlap: "taxis", "chemotaxis" and
  "leukocyte chemotaxis" share most of their genes.

## Your own data

1. Keep the background to the genes your test could find.
2. Name the release of each gene set collection; they change.
3. Test the genes up and the genes down apart as well as together.

## Exercises

1. How many of MSigDB's 50 hallmark sets of mouse hold more than 150 genes?
2. How many of the genes that code for proteins are on the Y chromosome?
3. Test the X and Y table of the lesson on both sides: what is Fisher's p, to three digits?
