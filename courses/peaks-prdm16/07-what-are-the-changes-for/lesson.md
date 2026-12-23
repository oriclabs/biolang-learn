# What are the changes for?

**The question.** H3K27ac changes at 926 sites when PRDM16 is missing. Which genes are near them, and what do
these genes do?

**Why it matters.** A list of positions says nothing to a biologist. Genes do. But the step from a site to a gene, and from
genes to a process, can create a result out of nothing. This lesson shows both the usual way and how to check it.

**The goal.** Name the nearest gene of each site, see where the changed sites lie, and test which processes the genes belong
to. Then ask whether sites drawn by chance would give the same answer.

## What you will learn

- See whether changed sites lie in other places than the rest.
- Test the genes near changed sites for processes, against the right background.
- Read a dot plot and a map of terms.
- Check whether a term is found only because its genes have many sites.

## Data

| File | What it holds |
|---|---|
| `dbObj.rds` | the 85,868 sites of the lesson *Which peaks change?* |
| `cKO_enriched.bed` | 594 sites that are stronger without PRDM16, as the course found them |
| `WT_enriched.bed` | 332 sites that are weaker without PRDM16 |
| `TxDb.Mmusculus.UCSC.mm10.knownGene_3.10.0.tar.gz` | where the genes of the mouse lie, 25 MB |
| `org.Mm.eg.db_3.22.0.tar.gz` | which mouse gene belongs to which term, 93 MB |
| `GO.db_3.22.0.tar.gz` | the names of the terms, 25 MB |

The **Gene Ontology** (GO) is a shared list of terms for genes. It has three parts: the process a gene takes part in (BP), the
place in the cell where it works (CC) and what it does as a molecule (MF).

The BioLang program uses the package genesets. Install it once with `bl install genesets`.

## Step: Read the sites and what became of them.

Each site is marked as stronger, weaker or the same. The lists are the course's own, so that every program here starts from the
same sites. "Up" in the figures means stronger without PRDM16.

## Step: Name the nearest gene of every site.

This is done as in the lesson *Where are the peaks?* 85,859 sites get a gene, 17,222 genes in all. The other nine lie on pieces of the
genome without genes.

The nearest gene is a guess. H3K27ac marks enhancers, and an enhancer can act on a gene far away and skip the one beside it.

## Step: Draw where the sites lie.

| | All sites | Changed | Stronger | Weaker |
|---|---|---|---|---|
| Within 1,000 bases of a gene's start | 20.5% | 6.4% | 7.6% | 4.2% |
| In an intron | 38.0% | 44.9% | 46.3% | 42.5% |
| Between genes | 29.0% | 36.3% | 32.0% | 44.0% |

The changed sites are rarely at the start of a gene. They lie in introns and between genes, where most enhancers are. This fits
what the study says about PRDM16: it acts on enhancers.

One thing to watch in R: `plotAnnoBar` gives its colours in order, so when a kind of place is missing, every colour after it
moves. In R's figure of the weaker sites, yellow is gone and "Distal Intergenic" is violet. Here each kind keeps its colour.

## Step: Draw how far the sites are from the start of a gene.

The same in distances: 73% of all sites, but 87% of the changed ones, are more than 3,000 bases away from the nearest start. The
left side is before the gene, the right side is in it or after it.

## Step: Test which processes the genes near the stronger sites belong to.

The 594 stronger sites are near 509 genes, and 446 of them have a process. Of the 15,266 genes near any site that have one, 483 belong to
*axonogenesis*, the growth of nerve fibres. By chance 14 of our 446 would. There are 33.

The **hypergeometric test** gives the chance of 33 **or more**. (The course prints the formula for exactly 33. That is only the first part of
the sum.) Each part of GO is tested and corrected by itself.

17 terms remain. Most are about synapses, the contacts between nerve cells, and about axons and cilia.

The **background** is every gene near a tested site, not every gene of the mouse. The first exercise shows what goes wrong otherwise.

## Step: Draw the terms.

In the dot plot, further right means a larger share of the genes, a larger dot more genes, and red a smaller p-value.

The course says that the plot shows the terms with the largest share. It does not: it takes **the first ten rows of the table** and
then sorts them by share. The table lists processes first, then places in the cell. So three heart terms with 5 genes each are drawn, and
*distal axon* with 25 genes is not.

In the second figure two terms are joined when at least a fifth of their genes are the same. The 17 terms are a few
topics: synapses, cilia, the tip of the axon, the rhythm of the heart. Only the lines mean something, not the places.

## Step: Ask the same of the weaker sites.

With the same limits one term is left, *presynaptic membrane*. The course found none with the GO of its day. With the limit raised to 0.1
there are 21, mostly about cells that divide and cells that move.

Raising a limit after seeing an empty table is fine for getting ideas. It is not a finding: at 0.1, about one in ten such terms is expected
to be wrong. Also note which limit you change. `enrichGO` has two, for the adjusted p-value and for the q-value, and a term must pass both.

## Step: Ask what sites drawn by chance would find.

This step is not in the course, and it changes the answer.

The test treats every gene as equally easy to hit. But we drew sites, not genes. A gene here has 5 sites near it on average, and a gene of
axonogenesis has 11: many of them are long. More sites, more chances.

So count again. If 594 of all sites were drawn blindly, how many genes of each term would be hit?

| Term | Found | Expected, by genes | Expected, by sites |
|---|---|---|---|
| axonogenesis | 33 | 14.1 | 33.1 |
| postsynaptic density | 33 | 13.6 | 31.7 |
| asymmetric synapse | 34 | 14.3 | 33.3 |
| photoreceptor cell cilium | 11 | 3.0 | 4.2 |
| granulocyte migration (weaker) | 9 | 1.8 | 2.4 |

**The strongest results are what chance would give.** Sites near genes for axons and synapses are common among all sites of this tissue, which is
the cortex of the brain, and no more common among those that changed. The first line would have made a fine headline, and it would have been wrong.

The last column of the table, `p_sites`, tests the sites themselves. Of the 17 terms of the stronger sites, 8 stay below 0.05: the cilia, the
heart rhythm and the cell's leading edge. Of the 21 terms of the weaker sites, 19 do. The terms that looked weak hold up better than
the ones that looked strong.

These p-values are not corrected for the number of terms, and they treat sites side by side as independent, so they too are a filter and not a proof.
The web tool GREAT, which the course describes, counts by regions for the same reason.

## Common mistakes

- **Forgetting that genes have different numbers of sites.** The usual test for genes was made for RNA-seq. For sites,
  check it as above, or use a tool that counts regions.
- **Taking the nearest gene as the target.** It is often another one. Data on expression, or on contacts in the genome, can tell.
- **Using all genes as the background.** Genes that are silent in the tissue have no sites and cannot be on the list.
- **Reading a dot plot as the whole result.** It shows ten rows. Look at the table.
- **Counting terms as findings.** Terms share their genes. Count topics.

## Your own data

1. Keep the table of all tested sites. You need it for the background.
2. Annotate all sites, then split them into stronger and weaker.
3. Test each list against the genes near all tested sites.
4. Work out how many genes chance sites would hit, and drop the terms that are no better.
5. Write down the versions of the gene model and of GO. The results change with both.

## Exercises

1. Leave out the background, so that all genes of the Gene Ontology are used. How many terms do the stronger sites give at a q-value of 0.05?
2. Test the stronger and weaker sites as one list. How many terms are there?
