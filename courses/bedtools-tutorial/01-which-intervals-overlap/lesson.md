# Which intervals overlap?

**The question.** The human genome holds 28,691 CpG islands, short stretches rich in C followed by
G. Which of them lie in exons, how much do they share, and which meet no exon at all?

**Why it matters.** Genes, peaks, variants and chromatin states are all intervals: a chromosome, a
start and an end. Most questions about them come down to one: what lies on what? `bedtools
intersect` answers it, and is one of the most used commands in genomics.

**The goal.** Ask the same question in seven ways, from the shared bases to the islands without any
exon, and see that five programs give the same answers. The BioToolX and BEDTools scripts write the
same files, byte for byte, which you can check yourself at the end.

## What you will learn

- What an overlap is, and the forms an answer can take: the shared part, both intervals, the number
  of bases, a count, or nothing.
- How to ask for a least share of overlap.
- Why a large file should be sorted, and how to compare with several files at once.

## Data

The files of the tutorial, for the human genome hg19. All are BED files: the start counts from 0,
and the end is the first base after the interval.

| File | What it holds |
|---|---|
| `cpg.bed` | 28,691 CpG islands |
| `exons.bed` | 459,752 exons of RefSeq genes, one line for each transcript |
| `gwas.bed` | 17,680 SNPs that genome-wide association studies found |
| `hesc.chromHmm.bed` | 619,061 intervals with the chromatin state of embryonic stem cells |

## Step: Which parts of the CpG islands lie in exons?

The plain answer is the shared part of each pair: the interval that lies in both. There are 45,500.
An island that meets three exons gives three lines, as `CpG:_29` does here, because three
transcripts have an exon there.

## Step: Which exon does each island meet?

The shared part says nothing about the other file. `-wa -wb` writes the whole interval of both
files instead, side by side.

## Step: How many bases do they share?

`-wo` adds the number of shared bases as the last column. The first island shares 50 bases with its
exon, the second lies in its exon with all of its 439.

## Step: How many exons does each island meet?

`-c` writes each island once, with the number of its exons, also when that is 0. 18,845 of the
28,691 islands meet at least one exon.

## Step: Which islands meet no exon?

`-v` turns the question round: the 9,846 islands without any exon. With the 18,845 from the step
before, that makes all 28,691.

## Step: Which exons cover at least half of an island?

One shared base is enough for an overlap. `-f 0.50` asks for more: the exon must cover at least half
of the island. Of the 45,500 pairs, 12,669 stay.

## Step: What changes when the files are sorted?

Nothing in the result: 14,897 lines, for SNPs and chromatin states. What changes is the work. With
`-sorted`, BEDTools reads both files side by side and keeps only what it needs, where it otherwise
holds the second file in memory. All files must then be sorted by chromosome and start.

Five of these SNPs share no base, as their start and end are the same: an insertion between two
bases. Every program here counts them as overlaps.

## Step: What do several files say at once?

`-b` takes several files, and `-names` says which one each line is from. Exons meet 45,500 times
with CpG islands, 3,439 times with SNPs and 492,271 times with chromatin states: 541,210 lines.
