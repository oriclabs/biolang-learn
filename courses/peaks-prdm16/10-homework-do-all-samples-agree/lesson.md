# Homework 2: do all samples agree with the call?

**The question.** The second homework of the course asks you to judge three sites by eye, and to say where the changed sites lie. How do these answers hold up
when all samples are counted and the words are tested?

**Why it matters.** Looking at a genome browser and at bar plots is how a result is usually explained to others. Both invite claims that the numbers do not
carry: "clearly different", "never in this place", "slightly closer".

**The goal.** Answer every question of the homework from our own run, compare with the course's answer key, and say where the key is wrong or says
too much.

## What you will learn

- Check a site in every replicate, not in one of each group.
- Treat a value near the limit as what it is.
- Tell "none found" from "never".
- Test whether two lists of sites lie in different places.

## Data

| File | What it holds |
|---|---|
| `dbObj.rds` | reads of all six samples at 85,868 sites |
| `cKO_enriched.bed` | 594 sites that are stronger without PRDM16, as the course found them |
| `WT_enriched.bed` | 332 sites that are weaker without PRDM16 |
| `TxDb.Mmusculus.UCSC.mm10.knownGene_3.10.0.tar.gz` | where the genes of the mouse lie, 25 MB |

Two parts of the homework are done in full in earlier lessons, with all their figures: loading, ordering, naming and colouring tracks in *Do the reads agree
with the call?*, and the bar plots and the processes of the weaker sites in *What are the changes for?*

## Step: Read the reads at every site.

The key shows replicate 3 of each group. The table has all three. The reads of the control are taken off, and every sample is scaled to the same
number of reads.

## Step: Look at the three sites in all six samples.

| Site | WT | cKO |
|---|---|---|
| chr13:64400764-64401164 | 20, 13, 20 | 0, 0, 0 |
| chr1:131492210-131492610 | 37, 34, 43 | 40, 33, 40 |
| chr7:130677389-130677789 | 41, 35, 31 | 21, 15, 11 |

**Chromosome 13, called changed.** The key says: "Yes, this looks like a correctly called differentially bound peak." We agree. All three WT samples have the
peak, none of the cKO samples has a read more than its control.

**Chromosome 1, called unchanged.** The key says: "Yes, this does **not** look like a correctly called non-differentially bound peak." This contradicts
itself, and the "not" seems to be a slip. The site is called unchanged, and that is right: the six samples are alike.

**Chromosome 7, called unchanged.** The key says "Maybe". See the next step.

## Step: Test them.

| Site | cKO over WT | p-value | FDR |
|---|---|---|---|
| chromosome 13 | 0 | 5e-7 | 0.0003 |
| chromosome 1 | 0.99 | 1 | 1 |
| chromosome 7 | 0.44 | 6e-4 | 0.0503 |

The site on chromosome 7 misses the limit of 0.05 by 0.0003. The course's note says 0.051, and DiffBind with today's packages 0.052. In every WT sample the
site is stronger than in every cKO sample, and on average more than twice as strong.

"Not significant" here does not mean "the same". A good answer is: probably weaker without PRDM16, not proven by three samples.

## Step: See how many sites lie near the limit.

There are 98 sites with an FDR from 0.04 to 0.05, and 96 from 0.05 to 0.06. The first are on every list and the second on none, though there is next to no
difference between them. Another version of a package moves some over the line. So do not build a story on one site near 0.05, on either side of it.

## Step: Name the kind of place of every changed site.

This is done as in the lesson *What are the changes for?*

## Step: Test the difference between the two lists.

| Place | Stronger | Weaker | p-value |
|---|---|---|---|
| Promoter | 85 (14.3%) | 32 (9.6%) | 0.05 |
| 5' UTR | 1 (0.2%) | 0 | 1 |
| 3' UTR | 15 (2.5%) | 4 (1.2%) | 0.2 |
| Exon | 25 (4.2%) | 9 (2.7%) | 0.3 |
| 1st intron | 106 (17.8%) | 20 (6.0%) | **2e-7** |
| Other intron | 169 (28.5%) | 121 (36.4%) | 0.015 |
| Downstream | 3 (0.5%) | 0 | 0.6 |
| Distal intergenic | 190 (32.0%) | 146 (44.0%) | **4e-4** |

Eight tests were made, so take only p-values below 0.05 / 8 = 0.006 as a finding. Now to the key:

- **Weaker sites are "more likely to be in other intronic and distal intergenic regions".** The second holds. The first is likely, but not sure after eight tests.
- **Weaker sites "are never in the 5' UTR or downstream".** There are none among 332. But of the 594 stronger sites only 1 and 3 are there. With numbers this
  small, none is what you expect. "Never" is not a result.
- **Stronger sites have "a similar feature distribution to all significantly DE peaks".** They must: they are nearly two thirds of them. The
  comparison that says something is stronger against weaker.
- **What the key leaves out** is the clearest difference: the first intron has 18% of the stronger sites and 6% of the weaker ones.
- **Stronger sites are "slightly closer" to the start of a gene, weaker ones "slightly further".** The direction is right, and it is not slight. Half of the stronger sites lie
  within 25,000 bases of a start, half of the weaker ones within 39,000 (p-value 1e-5).

Why the places differ, the data do not say. Enhancers in a first intron and enhancers far away may be used by different genes.

## The question about processes

The key finds no process for the genes near the weaker sites "with a p-value cutoff of 0.05 (and a q-value cutoff of 0.05)". It then raises the limit to 0.1 and finds
some. Our run of the same test, in *What are the changes for?*, gives one term at the first limit, *presynaptic membrane*, because the Gene Ontology has
grown since. At the second limit there are 21.

Two remarks on the key:

- It changes `qvalueCutoff = 0.05` into `pvalueCutoff = 0.1` and says so. But this moves **two** limits: with `qvalueCutoff` left out, `enrichGO` goes back to its
  default of 0.2 for it. Also, `pvalueCutoff` is applied to the adjusted p-value, not to the raw one.
- It calls the genes "downregulated". What went down is a histone mark near them. Whether the genes did needs RNA-seq.

## Common mistakes

- **Showing one replicate.** The others may say something else. Show all, or their mean and spread.
- **Treating 0.049 and 0.051 as opposites.**
- **Explaining an empty group.** First ask how many you would expect.
- **Comparing a part with the whole.** Compare the parts with each other.

## Your own data

1. For every site you show, look up the reads in all samples.
2. Give the FDR with it, also when it is above the limit.
3. Before writing "more", "never" or "closer", count both groups and test.
4. Count your tests, and correct for them.

## Exercises

1. One of the cKO samples is from a male and the other samples are from females (see homework 1). This could give false changes on X and Y. How many of the changed sites are there?
2. Suppose the weaker sites lie in a 5' UTR as often as the stronger ones, 1 in 594. What is the chance that none of the 332 does?
