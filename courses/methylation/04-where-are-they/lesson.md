# Where are they?

**The question.** Are the 133 sites that differ in genes, in promoters, or elsewhere?

**Why it matters.** A list of places says little. Methylation in a promoter often goes with a silent gene, while in the middle of a gene it often goes with an active one. So the place decides what a change may mean.

**The goal.** Put each site beside genes and CpG islands, and compare with all sites that were tested.

## What you will learn

- How to ask which part of a gene a place is in.
- Why a table of places needs a comparison.
- What CpG islands and shores are.
- How to sum up methylation for each promoter.

## Data

The four files of the first lesson, a list of genes and a list of CpG islands.

The files belong to [methylKit](https://bioconductor.org/packages/release/bioc/vignettes/methylKit/inst/doc/methylKit.html), a package of Bioconductor, and hold a small part of human chromosome 21 (genome version hg18). The lesson follows a part of its guide and compares the numbers it prints with ours.

## Step: Take the sites that differ

We use the rule of the last lesson, with a difference of more than 25 points. That leaves 133 sites. One site differs by exactly 25 and drops out.

## Step: Which parts of genes are they in?

A promoter is here the 1,000 letters on each side of the start of a gene.

A site can be in several parts at once, as genes overlap and have several forms. The first column counts every part, so it adds up to more than 100. The second takes the first that fits, in the order promoter, exon, intron. All sites in exons are also in a promoter, so exons drop to 0.

57 percent are in none of them.

## Step: How far is the next gene start?

Two groups appear: one within a few hundred letters of a gene start, and a larger one about 100,000 away. The median is 45,158.

The guide counts both ends, so a site on the start itself has distance 1. We do the same.

## Step: Are they in CpG islands?

This comparison with all sites is ours.

**CpG islands** are stretches with many C-G pairs, often at the start of genes. The 2,000 letters on each side are the **shores**.

49 percent of the sites that differ are in islands. That sounds like a lot, but 54 percent of all tested sites are. This kind of experiment picks islands.

The direction tells more. Of the sites that gained methylation 87 percent are in islands, and of those that lost it none. Gains in islands and losses elsewhere are a known pattern of many cancers. With one small part of one chromosome this is only a hint.

## Step: How methylated is each promoter?

We add up the reads of test1 in each promoter. The first has 81 sites and is 84 percent methylated. The sixth is only 5 percent methylated.

Look at the number of sites too. The fourth promoter rests on one site with 10 reads.

## Exercises

1. How many CpG islands does the list have on chromosome 21?
2. How long are they on average?
3. What share of the reads of test1 inside islands is methylated?

## Common mistakes

- Giving percentages of a list without those of all sites tested.
- Mixing files of different genome versions. The genes here must be of hg18, as the sites are.
- Taking the nearest gene for the gene that is affected.
