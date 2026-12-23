# Homework 1: does the ChIP stand out from the input?

**The question.** Every ChIP sample has a control, the **input**: the same DNA without the antibody. Can the ChIP samples be told from their
inputs by their reads alone? And how many peaks do the three samples without PRDM16 (cKO) share?

**Why it matters.** If a ChIP sample looks like an input, the experiment did not work, and every peak in it is in doubt. This is the first thing to ask of
new data.

**The goal.** Do the first homework of the course: the comparison of the lesson *How alike are the samples?* with the inputs added, and that of
*How many peaks do replicates share?* for the cKO samples. Every answer comes from our own run and is then compared with the course's answer key.

Try it yourself first. The two lessons have everything you need.

## What you will learn

- Judge from a PCA whether a ChIP worked.
- Find out why one sample lies apart.
- Say what a peak found in one replicate is worth.

## Data

| File | What it holds |
|---|---|
| `multiBAMsummary.tab` | reads of the six ChIP samples and their six inputs in 273,169 pieces of the genome, 10,000 bases each |
| `cKO_H3K27ac_ChIPseq_REP1_peaks.narrowPeak` and two more | the peaks of the three cKO samples |

## Step: Read the reads of the ChIP and input samples.

An `i` in the name marks an input: `cKO_i1` belongs to `cKO_1`.

The samples were not sequenced equally deep. The inputs `WT_i1` and `WT_i2` have 101 million counted reads each, `cKO_1` has 14 million.

## Step: Draw the samples on the principal components.

The counts are first put on a scale where the spread of a bin does not grow with its level (`vst`). DESeq2 fits a curve to do this. **These bins do not
follow its curve**, and it says so in a message: it "was not well captured", and "a local regression fit was automatically substituted". In BioLang you ask for
that with `trend: "local"`. Without it, the first component would hold 90% of the variance and not 84%.

**Answer.** The first component holds 84% of the variance and separates ChIP from input without exception. The second holds 3%.
The key says the same.

The key stops there, but the figure shows more. The second component is nearly one sample: `cKO_i3`, an input, lies far below all others. Its ChIP
partner `cKO_3` is the lowest of the ChIP samples.

## Step: Find out why one sample lies apart.

This step is not in the homework. A look at the chromosomes answers it:

| Input | Reads on X, against the other chromosomes | Reads on Y |
|---|---|---|
| `cKO_i1`, `cKO_i2` | 0.98, 0.97 | 0.002, 0.002 |
| `cKO_i3` | **0.53** | **0.025** |
| `WT_i1`, `WT_i2`, `WT_i3` | 0.99, 0.98, 0.94 | 0.002, 0.003, 0.003 |

The input of the third cKO replicate has half the X and ten times the Y. **It is from a male, and the other five are from females.** Nothing is wrong with
the sample. But sites on X and Y that differ between WT and cKO may show the sex of one animal and not the loss of PRDM16.

## Step: Draw how alike every pair of samples is.

**Answer.** Yes, there are blocks, two of them: ChIP and input.

| Pairs | Lowest correlation | Highest |
|---|---|---|
| two ChIP samples | 0.97 | 0.98 |
| two inputs | 0.95 | 0.99 |
| one of each | 0.73 | 0.80 |

Within the blocks, WT and cKO are mixed, as the key says. That is no contradiction to the earlier lesson, where the genotypes did separate:
there the inputs were not in the picture. Here the difference between ChIP and input is so large that nothing else shows.

## Step: Merge the peaks of the cKO replicates.

Peaks that overlap are joined into one region, as before. There are 105,176 regions.

## Step: Draw the overlaps.

**Answer.** 53,456 regions, half of all, have a peak in all three replicates. The key says about 53 thousand.

**Answer.** 12,200 regions are found only in replicate 1, 10,815 only in replicate 2 and 13,046 only in replicate 3. The key has the same numbers.

One word matters here: these are **regions**, not peaks. The key speaks of peaks. Two peaks of one replicate can lie in one region if a wide peak of another joins
them. For regions of a single replicate it makes no difference, for the shared ones it does.

## Step: Look at the peaks that only one replicate has.

This step is not in the homework. Are the lone peaks real?

| Replicate | Peaks | Alone | Median enrichment, alone | Median, all peaks |
|---|---|---|---|---|
| 1 | 86,148 | 12,200 | 4.4 | 6.7 |
| 2 | 83,089 | 10,815 | 4.2 | 6.4 |
| 3 | 91,053 | 13,046 | 4.3 | 6.3 |

They are weak: just above the limit where a peak is called at all. Many of them are probably there in the other replicates too, a little below the limit. "Unique to
replicate 1" often means "nearly missed in the other two".

## Common mistakes

- **Reading the share of a component as quality.** 84% says that ChIP and input differ. It says nothing about WT and cKO.
- **Writing the share into the label by hand.** The key does so. With other data the label is then wrong. Work it out.
- **Ignoring messages.** DESeq2's note about the curve explains a number that would otherwise be a riddle.
- **Taking a lone peak for a difference.** That needs a test, as in *Which peaks change?*

## Your own data

1. Count reads in bins for all samples, inputs too, for example with deepTools' `multiBamSummary bins`.
2. Draw the PCA. ChIP and input must separate. If one ChIP sample lies with the inputs, stop there.
3. Look at the samples that lie apart, one by one. Check the sex of the animals first; it is quickly done.
4. Then leave the inputs out and compare the groups.

## Exercises

1. Leave out the chromosomes X and Y and draw the PCA again. Does `cKO_i3` still lie apart on the second component?
2. How many regions would you keep if you asked for a peak in at least two of the three cKO replicates?
