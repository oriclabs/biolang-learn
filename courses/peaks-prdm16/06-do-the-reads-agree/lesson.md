# Do the reads agree with the call?

**The question.** The test in the last lesson says that three places in the genome changed, did not
change, or nearly changed. Do the reads themselves show the same?

**Why it matters.** A test gives a number for every site, right or wrong. Looking at the signal is how
errors are found: a site beside the real peak, a peak that is in the control too, a change that is only
a matter of scale.

**The goal.** Draw the signal of one normal sample (WT) and one without PRDM16 (cKO), each with its
control, at three sites, and say for each whether the call looks right.

**The download is large: 738 MB**, and 755 MB more once unpacked. The program itself takes under a minute.

## What you will learn

- What a bigWig file holds, and what its numbers mean.
- How to go to a region and read only that part of a large file.
- Why tracks must have the same scale before they are compared.
- How to judge a called site by eye.

## Data

| File | What it holds |
|---|---|
| `WT_H3K27ac_ChIPseq_REP3.bigWig` | signal of H3K27ac in a normal sample |
| `WT_H3K27ac_input_REP3.bigWig` | its control, DNA that was not enriched |
| `cKO_H3K27ac_ChIPseq_REP3.bigWig` | signal of H3K27ac without PRDM16 |
| `cKO_H3K27ac_input_REP3.bigWig` | its control |
| `WT_enriched.bed`, `cKO_enriched.bed` | the sites found stronger in WT and in cKO |

The course opens these files in **IGV**, a free program for looking at genomes, and that is a good way to
follow along: choose the genome *Mouse mm10*, then *File > Load from File*. Here the same views are drawn
by a program, so that they can be repeated and their numbers checked.

## Step: Open the tracks.

A **bigWig** holds one number for each place in the genome, and an index. The index makes it possible to
read one region without reading the rest. A **BED** file is a list of places.

The order matters when looking: here the two WT tracks come first, then the two cKO tracks, each signal
above its control. In IGV the BED files appear in the lower part of the window, not beside the signal, and
a track is moved by dragging its name.

IGV also opens files from a web address. The course does this with the VISTA enhancers, places tested for
enhancer activity in mice, but **the address it gives is for the wrong genome**: it contains `mm39`, and the
data here are placed on `mm10`. The two number their bases differently, so those enhancers would be drawn in the wrong
places. The right address is
`https://hgdownload.soe.ucsc.edu/gbdb/mm10/vistaEnhancers/vistaEnhancers.bb`.

## Step: See what one read is worth.

| Track | One read | Reads | Sum over the genome |
|---|---|---|---|
| WT ChIP | 0.0663 | 15,090,946 | 199,999,626 |
| WT Input | 0.0592 | 16,887,356 | 199,999,303 |
| cKO ChIP | 0.0576 | 17,372,693 | 199,999,436 |
| cKO Input | 0.0506 | 19,752,618 | 199,998,802 |

The samples were not sequenced equally deep, so the course's authors multiplied each track by one million over
its number of reads. The smallest value in a file is therefore a single read, and one million divided by it
gives the number of reads back.

The sums are all 200 million: one million reads, each drawn 200 bases long. So the four tracks can be compared
with each other directly.

## Step: Draw the whole genome.

Each line is the mean of 5 million bases. This is what IGV shows before you go anywhere. The two ChIP tracks
go up and down, because H3K27ac gathers where there are active genes. The two controls are flat, as they should
be.

At the right end is a surprise. In the WT control, chromosome X is nearly as high as the others; in the cKO
control it is about half as high (0.045 against 0.083 on chromosome 1). That is what one X instead of two looks
like: the WT sample is probably from a female and the cKO sample from a male. Differences on X between
these two may have nothing to do with PRDM16.

## Step: Go to one site.

The site chr13:64,400,764-64,401,164 is one of those found stronger in WT. The view adds 1,000 bases on each side,
to show what is around it. The blue block under the tracks is the site.

Each track here has a scale of its own, as when IGV opens a file. All four seem to have peaks. Read the numbers on the
left before believing it: the first track goes up to 0.99, the others only to about 0.2 or 0.3, which is four to
six reads.

## Step: Give the tracks one range.

There are two ways:

1. **A range you choose.** The course sets the first track to 0-2. The peak becomes half as high and nothing
   else changes, so with only one track set, the four can still not be compared.
2. **One range for all**, up to the highest value among them. IGV calls it *Group Autoscale*, and it follows when you go
   to another place.

With one range only one peak is left, and it is in WT. Short names and a second colour for cKO make the figure
easier to read. This is the view to judge by.

## Step: Judge three sites.

The mean signal over each site, and whether the site is in one of the two lists:

| Site | WT ChIP | WT Input | cKO ChIP | cKO Input | In a list |
|---|---|---|---|---|---|
| chr13:64,400,764-64,401,164 | 0.70 | 0.14 | 0.08 | 0.15 | stronger in WT |
| chr1:131,492,210-131,492,610 | 1.04 | 0.03 | 1.10 | 0.07 | no |
| chr7:130,677,389-130,677,789 | 1.11 | 0.08 | 0.40 | 0.06 | no |

**Chromosome 13: called changed, and it looks right.** WT has a clear peak, five times its control. In cKO there
is no more signal than in the control.

**Chromosome 1: called unchanged, and it looks right.** Both have a broad peak of about the same height, inside the
gene *Srgap2*. (The course's answer says that it "does not look like a correctly called" site, which seems
to be a slip: its own figure shows two equal peaks.)

**Chromosome 7: called unchanged, and it is not clear.** The signal in WT is nearly three times that in cKO, in the gene
*Tacc2*. Its FDR is 0.051, just over the limit of 0.05. The figure shows one pair of samples; the test saw three, and how
much they differ within a group. This site may well be a real change that the experiment was too small to
prove. A limit has to be somewhere, and 0.051 is not evidence that nothing happened.

## Common mistakes

- **Comparing tracks with different scales.** The most common error with genome browsers. Look at the
  numbers on the axis first.
- **Mixing versions of the genome.** Positions of mm10 and mm39 look alike and mean different places. Nothing warns you.
- **Leaving out the control.** A peak that is in the control too is not a peak of the histone mark.
- **Choosing the examples that agree.** A figure of one good site proves nothing about the other 900. Look at some near
  the limit, and at some taken by chance.
- **Counting from the wrong number.** BED and bigWig count from 0, IGV and R from 1. The course's BED files
  were written without taking 1 off, so every block starts one base late.

## Your own data

A track like these is made from an alignment, a sorted BAM file, with two free tools:

- **bedtools** counts the reads over each base: `bedtools genomecov -ibam sample.bam -bg -fs 200 -scale $SCALE_FACTOR`.
  `-fs 200` lengthens each read to 200 bases, as was done here, and the scale is one million over the number of mapped reads. The
  result, sorted by chromosome and start, is a bedGraph.
- **bedGraphToBigWig**, from UCSC, turns it into a bigWig: `bedGraphToBigWig sample.bedGraph chrom.sizes sample.bigWig`.

The course sets the scale with a line that begins `$SCALE_FACTOR=`. The shell refuses that: leave out the `$` where a name is
being set.

BioLang can make the bedGraph of a small alignment without other tools. With the reads in a list, `coverage(interval_tree(places))`
gives the depth of every stretch, and `write_bedgraph` writes it once the depth is scaled. It reads bigWig files but does not
write them.

1. Count the mapped reads of each sample, and scale each track by one million over that number.
2. Check the scaling: the sums over the genome should be the same.
3. Pick sites of three kinds: surely changed, surely not, and near the limit.
4. Draw every sample with its control, all with one range.
5. Write down what you see before you look at the p-value.

## Exercises

1. How many reads lie over the highest point of the WT ChIP track in chr13:64,399,764-64,402,164?
2. What are the mean signals of WT ChIP and cKO ChIP at the first site of `cKO_enriched.bed`?
