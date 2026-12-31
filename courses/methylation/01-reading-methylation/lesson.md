# Reading methylation

**The question.** How do we get from reads of DNA to the share of cells in which a site is methylated?

**Why it matters.** A methyl group on a C can switch a gene off without changing its letters. It differs between tissues, with age and in cancer. All studies of it begin with a table like the one in this lesson.

**The goal.** Read four samples, see how methylated their sites are, and find the sites that were read suspiciously often.

## What you will learn

- What bisulfite sequencing measures.
- Why most sites are either nearly always or nearly never methylated.
- How to spot sites with too few or too many reads.

## Data

Four small files: two test samples and two controls, with one row for each site.

The files belong to [methylKit](https://bioconductor.org/packages/release/bioc/vignettes/methylKit/inst/doc/methylKit.html), a package of Bioconductor, and hold a small part of human chromosome 21 (genome version hg18). The lesson follows a part of its guide and compares the numbers it prints with ours.

## Step: What is in a file of calls?

DNA is treated with bisulfite, which turns a normal C into a T but leaves a methylated C as it is. So at each place with a C we count: reads with a C say methylated, reads with a T say not.

A row holds the place, the strand (F or R), the number of reads (coverage), and the percentages of C and T. We turn these back into counts, since 50 percent of 10 reads says much less than 50 percent of 400.

These files hold only sites with 10 reads or more. The samples differ in depth: the median is 43 reads in test1 and only 15 in control2.

## Step: How methylated are the sites?

The histograms have two peaks, one near 0 and one near 100. That is what we expect. In one cell a site is methylated or it is not, and most cells of a tissue agree.

A sample with one broad peak in the middle would be a reason to stop and ask what happened.

The samples are not equal. In test1 40 percent of the sites are below 20 percent, in test2 only 25 percent. But these are different sites, so do not compare them yet.

## Step: How often was each site read?

If a piece of DNA is copied too often in the laboratory, its sites get far more reads than others and a second peak appears at the right.

test1 has a second peak near 100 reads. The guide warns of such a peak. It can also come from the choice of regions, so it is a reason to look closer and no proof.

## Step: Which sites do we drop?

The usual rule keeps sites with at least 10 reads, and drops the 0.1 percent with the most. Here this removes only two or three sites from each sample. The next lessons use all sites with 10 reads, as the guide does.

## Exercises

1. How many sites of test1 have 100 reads or more?
2. Add up all reads of control1. What share of them says methylated?
3. How many sites of control1 are on the F strand?

## Common mistakes

- Averaging percentages without looking at the reads behind them.
- Taking a high number of reads for high quality. It may be one piece of DNA, copied many times.
- Reading 50 percent as a site that is half methylated. It is methylated in about half of the DNA molecules.
