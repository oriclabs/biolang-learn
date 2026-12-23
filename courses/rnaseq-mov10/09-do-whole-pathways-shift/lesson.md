# Do whole pathways shift?

**The question.** Do the genes of a pathway move together when a cell makes too much MOV10, even if
each of them moves only a little?

**Why it matters.** The last lesson started from a list of changed genes. A gene with a p-value of 0.051
was off that list, and one that doubled counted as much as one that rose by a tenth. **Gene set
enrichment analysis** (GSEA) needs no cutoff: it uses every gene and how much it changed.

**The goal.** A list of pathways that shift up or down as a whole, and a picture that shows how one does.

## What you will learn

- Rank all genes and find where the genes of a pathway lie.
- Read a running score, a normalized score and the leading genes.
- See which part of the result is chance, and what that means for the count of pathways.

## Data

| File | What it has |
|---|---|
| GSE50499_GEO_Ceman_counts.txt.gz | the counts of the first lesson |
| Homo_sapiens.GRCh37.75.gtf.gz | genes of Ensembl release 75, for their identifiers |
| Homo_sapiens.GRCh38.115.entrez.tsv.gz | the Entrez number of each Ensembl gene |
| c2.cp.reactome.v2025.1.Hs.entrez.gmt | pathways of Reactome, as packed by MSigDB |
| c6.all.v2025.1.Hs.entrez.gmt | signatures of cancer genes, from MSigDB |

A **pathway** is a chain of steps in a cell and the genes that carry them out.

The course takes its pathways from KEGG and colours KEGG's drawings with the package pathview. KEGG's
service is for academic users only, and its content changes from week to week. This lesson uses
**Reactome** in a fixed release, which anyone may use (CC BY 4.0), so you get the numbers printed here.

## Step: Rank every gene.

Each tested gene gets one number: its log2 fold change, shrunk as in lesson 4 so that weakly
measured genes do not fill the ends. The pathways name genes by Entrez number, so the genes are
looked up as in lesson 7. 13,752 genes remain, from the strongest rise to the strongest fall. MOV10
itself is second.

## Step: Test every pathway.

Walk down the ranked genes. When a gene belongs to the pathway the score goes up, more for a larger
change. When it does not, the score goes down a little. The furthest point from zero is the
**enrichment score** (es). If the pathway's genes are spread evenly, the score stays near zero. If
they gather at the top it peaks early, and if they gather at the bottom it dips late.

A large pathway reaches a given score more easily than a small one by chance. So the score is
compared with those of random gene sets of the same size. Dividing by their average gives the
**normalized score** (nes), which can be compared between pathways. How often chance does as well gives the
p-value, which is then adjusted for the 844 pathways tested. Only pathways with 20 to 500 ranked genes are tested.

182 pathways shift, 116 of them down and 66 up. The picture is that of the last lesson: splicing
goes down, the material between cells goes up. New are the steps of cell division, which go down.

The random sets make the count uncertain. With the same genes, R finds 207, and 179 of these are the same
pathways. The others all lie near the limit of 0.05: BioLang gives them between 0.04 and 0.11. Say "about 180", and do not
build on a pathway that only just made it.

## Step: Draw one pathway.

Each thin line is a gene of the pathway, at its place in the ranking. For splicing they crowd at the
right, among the genes that go down, and the running score has its low point there. For the material between
cells it is the other way round.

## Step: Name the leading genes.

The genes between the furthest point and the nearer end are the **leading genes**: they make the score.
For splicing these are 102 of the 212 genes. Start with them when you look for what
to test in the laboratory.

## Step: Try other gene sets.

Any file with sets of genes works. MSigDB has collections for pathways, for places on the chromosomes, for
targets of regulators and for cells of the immune system. Here 184 signatures of cancer genes are
tested. A cancer signature that shifts does not mean the cells became cancer cells: it says that the
same genes moved in that experiment.

## Step: Save the results.

Save all tested pathways, with the release of the gene sets and the seed of the random numbers.

## Beyond lists of genes

GSEA treats a pathway as a bag of genes. **Pathway topology** methods also use who acts on whom: a
change in the first gene of a chain counts for more than one in the last. The course shows SPIA for this. It
combines the over-representation of the last lesson with a second number, how far the changes
would travel along the pathway's arrows. BioLang has no such method yet, so it is not run here.

The course also names **co-expression**: genes that rise and fall together across many
samples may work together, even when nobody has named their pathway. It needs far more than eight samples.

## Common mistakes

- **Giving it only the changed genes.** GSEA needs all tested genes. A cut list has lost its middle, and the
  score loses its meaning.
- **Treating the p-value as exact.** It comes from random sets. Another seed moves it.
- **Reading "goes down" as "switched off".** The messages of these genes became fewer compared with other
  genes. The pathway may still run as before.
- **Counting overlapping pathways as separate findings.** "HIV infection" is on the list because it
  shares genes with splicing and with taking proteins apart, not because the cells are infected.

## Your own data

1. Rank all tested genes, once each, by one number that has a sign.
2. Use gene sets in a fixed release, and write the release down.
3. Run it with two or three seeds, and trust what stays.

## Exercises

1. Run the test again with seed 1. How many pathways shift, and how many of them are among the 182?
2. Rank the genes by the test statistic, the change divided by its standard error. How many pathways shift now?
