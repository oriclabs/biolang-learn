# How similar are twenty fetal tissues?

**The question.** DNase I cuts DNA where it lies open, so its cuts mark the regions a cell has in
use. Do samples of the same tissue have the same open regions, and can the tissues be told apart by
these regions alone?

**Why it matters.** Comparing experiments with hundreds of thousands of intervals needs one number
for each pair. With such a number, samples can be grouped, mixed-up samples are found, and repeats
can be checked before anything else is done with them.

**The goal.** Compute the Jaccard statistic for all 400 pairs of twenty samples, then draw them as a
principal component analysis and as a heatmap.

## What you will learn

- What the Jaccard statistic of two sets of intervals says.
- How to compute it for every pair, and make a table of the scores.
- How a principal component analysis and a heatmap show which samples are alike.

## Data

Open regions of twenty fetal samples: brain, heart, intestine, kidney, lung, muscle, skin and
stomach. The files are in one archive of the tutorial. `get_data` takes them out of it and gives them
the short names the tutorial makes later on.

| File | What it holds |
|---|---|
| `fHeart-DS16621.bed` and 19 more | the open regions of one sample: chromosome, start, end and a score |
| `cpg.bed`, `exons.bed`, `hesc.chromHmm.bed`, `genome.txt` | the files of the first two lessons, for the exercises |

## Step: How similar are two samples of the heart?

The Jaccard statistic is the number of bases that both files cover, divided by the number that
either covers: 0 for nothing in common, 1 for the same regions. Two hearts share 81,269,248 of
160,493,950 bases: 0.506.

## Step: How similar are heart and skin?

Two different tissues share less: 0.171.

## Step: How similar is every pair of the twenty samples?

Twenty samples make 400 pairs, with each sample against itself and each pair in both orders. The
tutorial runs them side by side with GNU parallel and makes the table with a small Python script;
here a loop and `awk` do both, so nothing else has to be installed.

## Step: Do samples of the same tissue lie together?

They do. Each sample is described by its twenty scores, and the first two components hold 28% and
16% of the differences between the samples. Intestine and muscle lie far from the others and close
together among themselves. Heart and brain overlap here, though the scores tell them apart, as the
next step shows. The tutorial calls this analysis a toy example: a heatmap suits scores better.

## Step: Which tissues are alike?

The heatmap puts samples with similar scores next to each other. Every tissue with more than one
sample forms its own block, heart and brain too. The skin sample stands alone.
