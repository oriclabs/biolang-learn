# What do the changes look like?

**The question.** The last lesson gave a table: thousands of genes, each with a change and a
p-value. What do these changes look like in the samples themselves?

**Why it matters.** A table hides what a plot shows at once: whether the samples of a group
agree, whether one sample alone makes a change, and whether the genes at the top of the list
are ones you would believe.

**The goal.** Four plots of the same results: one gene, the twenty surest, every gene that
changes as a heatmap, and all genes at once as a volcano plot.

## What you will learn

- Plot the counts of one gene, sample by sample.
- Read a heatmap whose rows are scaled, and know what the scaling hides.
- Read a volcano plot, and name the genes that matter on it.

## Data

The counts of the first lesson: each row a gene, each column a sample, each number the
reads counted for that gene.

| Group | Samples | Meaning |
|---|---|---|
| control | IR.1, IR.2, IR.3 | treated with an irrelevant siRNA |
| knockdown | KD.2, KD.3 | makes less MOV10 |
| overexpression | OE.1, OE.2, OE.3 | makes more MOV10 |

## Step: Get the changes and the normalized counts.

The test and the shrunken changes are those of the last lesson. The plots also need the
counts themselves, and a sample sequenced more deeply has more reads for every gene. Dividing
each count by its sample's **size factor** takes that out.

From here, "changes" means an adjusted p-value below 0.05 and a shrunken log2 fold change
beyond 0.58, which is up by half or more, or down by a third or more. 950 genes do.

## Step: Plot one gene.

MOV10 is the gene the experiment changed, so it is the first to look at. Its three
overexpression samples have 34 times the counts of the control, and its two knockdown samples
about two thirds. The samples of each group lie together: no single one makes the change.

The first plot spreads the points a little sideways, so that none hides another; only the
height means something. It is on a log scale, and 0.5 is added to each count so that a count
of 0 would still have a place. The second names each sample.

## Step: Plot the 20 surest genes.

The twenty genes with the smallest adjusted p-values, eight points each. All of them go up,
most of them two to three times. HSPA6 stands out: from about 6 reads to 440. MOV10 goes up
most in reads.

Look at the green points too: most of these genes are higher in the knockdown as well. COL2A1,
LAMC1 and TMCO1 go up about as much as in the overexpression. So the knockdown is not the
overexpression in reverse.

## Step: Draw every gene that changes as a heatmap.

Each row is a gene, each column a sample. Genes differ hugely in their counts, so with plain
counts the few largest would take all the colours. Each row is therefore **scaled**: its mean
is taken away and the rest divided by its standard deviation. A colour then says how far a
sample is from the gene's own mean, not how many reads it has.

The rows and columns are put in order by clustering, so genes that behave alike stand
together. The samples fall into their two groups, and the genes into two blocks: 723 that go
up and 227 that go down.

The rows are scaled first and then clustered, by pheatmap and by BioLang. The course says that
pheatmap scales only after clustering, for the colours. We checked with the version used here:
its two trees are those of the scaled values.

## Step: Draw a volcano plot.

A **volcano plot** has every tested gene: how large its change is from left to right, and how
sure from bottom to top, as minus the log10 of the adjusted p-value. The genes that change are
in blue. They fill the upper left and right; the red ones between them are unsure, small, or both.

MOV10 is at the very top edge. Its p-value is too small for the computer to store and becomes
0, whose logarithm is infinite. The point is drawn at the edge, so the height says "beyond
this", not a value.

## Step: Name the ten surest genes.

The names are moved clear of the points and of each other. MOV10 comes first, as it
should: the experiment worked. Then come H1F0, HIST1H1C, TXNIP and NEAT1.

## Step: Save the results.

The tables behind the plots, for other tools and to check the plots against.

## Common mistakes

- **Reading a scaled heatmap as an amount.** A dark red gene may have ten reads or ten
  thousand. The scaling also gives a gene that changes by half the same colours as one that
  changes a hundredfold.
- **Taking a heatmap of chosen genes for evidence.** These genes were chosen because they
  differ between the two groups, so the groups are bound to separate.
- **Plotting raw counts.** A sample with more reads in total looks higher for every gene.
- **Dropping genes with a p-value of 0.** They are the surest ones. Check that your plot
  still shows them.

## Your own data

1. Start with a gene you know must change, and look at it sample by sample.
2. Plot the samples of a few genes from the top of the list before believing any of them.
3. Choose your thresholds before drawing the volcano plot, and write them in its caption.

## Exercises

1. Plot TXNIP. What is its mean normalized count in the control and in the overexpression?
2. Of the 20 surest genes, how many have a higher mean in the knockdown than in the control?
