# Which processes change?

**The question.** 6,100 genes change when a cell makes too much MOV10. What do these genes do?

**Why it matters.** Nobody can read a list of 6,100 genes. If many of them work on the same thing,
such as cutting RNA to size, that says more than any single gene.

**The goal.** A list of processes that hold more changed genes than chance would give, and
pictures of how these processes and their genes hang together.

## What you will learn

- Test whether genes gather in a known group, and choose what to compare them with.
- See why genes that go up and genes that go down are best tested apart.
- Read a dot plot, a map of processes and a network of genes.

## Data

| File | What it has |
|---|---|
| GSE50499_GEO_Ceman_counts.txt.gz | the counts of the first lesson |
| Homo_sapiens.GRCh37.75.gtf.gz | genes of Ensembl release 75, for their identifiers |
| org.Hs.eg.db_3.22.0.tar.gz | which human gene belongs to which process, 105 MB |
| GO.db_3.22.0.tar.gz | the names of the processes, 25 MB |

The **Gene Ontology** (GO) is a shared list of terms for what genes do. It has three parts:
the *process* a gene takes part in, its *function* as a molecule, and the *place* in the cell where
it works. This lesson uses the processes. Terms are nested: a gene of "RNA splicing" is
also one of "RNA processing", so many terms overlap.

The BioLang program uses the package genesets. Install it once with `bl install genesets`.

## Step: Get the tested genes and their identifiers.

This repeats the test of lesson 1 and the lookup of the last one. 15,577 genes have an adjusted
p-value, and 14,352 of them get an Ensembl identifier. 6,100 of those change.

## Step: Get the gene sets.

A **gene set** is a list of genes with something in common, here a process. There are 15,044.

## Step: Test every process.

Of the 12,542 tested genes that are in any process, 416 belong to RNA splicing. If the 5,519
changed ones were drawn at random, about 183 of them would be splicing genes. There are 232. The
**hypergeometric test** gives the chance of 232 or more. It is asked once for each of 5,627
processes, so the p-values are adjusted, as in lesson 1.

38 processes remain. The surest are about RNA: how it is spliced, moved, broken down and
translated. That fits what MOV10 is, a protein that unwinds RNA, and what the study's authors expected.

The **background**, the genes to compare with, decides the answer. It must be the genes that
could have been on the list: those that were tested, not all human genes.

## Step: Test the genes that go up and those that go down.

Each direction alone gives far more: 127 processes for the genes that go up and 344 for those that go
down. They are also about different things. Genes for making ribosomes and splicing RNA go
*down*. Genes for the material between cells go *up*.

The test of all changed genes cannot show this. It mixes the two, and a process that moves one
way is thinned out by genes that move the other way.

## Step: Draw the processes as dots.

Each line is a process. Further right means a larger share of the changed genes, a larger dot
more genes, and red a smaller p-value. Large processes stand on the right because they are
large, so look at the colour as well.

## Step: Draw which processes share genes.

Two processes are joined when at least a fifth of their changed genes are the same. The
38 processes turn out to be a few topics: splicing, breaking down RNA and translation form one chain, and
the transport of RNA is a group of its own.

Only the lines mean something. The places are chosen so that joined circles come close
together. Another program, or another start, turns the map around.

## Step: Draw the genes behind the top five.

Each small dot is a gene, joined to every process it is in: blue goes up, red goes down.
Genes between two processes belong to both. The five processes hold 826 genes, and 70 of these
are in three or more. Where the crowd is too thick, names are left out.

The second figure shows five processes of our own choice, as you would for the ones your
study is about.

## Step: Save the results.

Save every process that was tested, not only the 38. Without the others nobody can tell what
was looked for and not found.

## Common mistakes

- **Taking all genes of the genome as background.** Genes that the cell never reads cannot
  change. Counting them makes ordinary processes look special.
- **Reading 38 terms as 38 findings.** Nested terms share their genes. Count topics, not terms.
- **Taking the result as proof.** The test says that genes gather in a process, not that the
  process runs faster or slower. It suggests the next experiment.
- **Forgetting the genes without a term.** 1,810 of the tested genes are in no process at all, so
  this test cannot see them.

## Your own data

1. Write down which genes were tested, and use them as the background.
2. Test up and down apart, and both together.
3. Note the version of the gene sets. Bioconductor brings out new ones twice a year, and your list changes with them.

## Exercises

1. Use all genes of the gene sets as the background. How many processes are over-represented now?
2. How many of the changed genes in "ribosome biogenesis" go down, and how many go up?
