# More columns than rows

**The question.** What changes when we measure more things than we have samples?

**Why it matters.** A single experiment today measures thousands of genes in a few dozen people. The usual methods were made for the opposite case: many people and a few measurements. Used without care they find a perfect answer to any question.

**The goal.** See with real data why like measurements disturb each other, and why a model with as many columns as rows explains everything and nothing.

## What you will learn

- What makes data high-dimensional.
- Why two like measurements should not be judged side by side in one model.
- Why R squared always rises when columns are added.

## Data

Measurements of 97 men before an operation for prostate cancer: `lcavol` is the volume of the tumour, `lweight` the weight of the prostate, `lbph` the amount of harmless growth, `lcp` how far the tumour
has grown out of the prostate, and `lpsa` a protein in the blood (PSA). The leading `l` says that these are logarithms. There are also `age`, `svi`, `gleason` and `pgg45`, which describe the tumour under the microscope.

**DNA methylation** of 37 blood samples: small chemical marks on the DNA, measured at 5,000 places, which we call sites. Values above zero mean that a site is mostly marked, values below that it is
mostly free. The age of each donor is known. 

The lesson follows a chapter of [High dimensional statistics with R](https://carpentries-incubator.github.io/high-dimensional-stats-r/01-introduction-to-high-dimensional-data.html), a course of the Carpentries Incubator,
and compares the numbers it prints with ours.

## Step: Which measurements go together?

With nine columns we can still look at every pair. The volume of the tumour goes with PSA (0.73), and `gleason` with `pgg45` (0.75). The last two are no surprise: `pgg45` is computed from Gleason scores.

## Step: Which of two like measurements counts?

Alone, `gleason` goes with age (p 0.008), and so does `pgg45` (p 0.006). Together in one model neither does (p 0.35 and 0.26).

Nothing has gone wrong. The model asks what each adds **when the other is already known**, and that is little, since both say nearly the same.

## Step: What if there are more columns than samples?

We explain age with 1, 5, 10 and up to 35 sites, taken in the order of the file. R squared climbs from 0.02 to 0.99. But these sites were not chosen for anything to do with age.

With 36 sites and 37 samples the model fits **any** numbers perfectly, even the donors' house numbers. The adjusted R squared takes the number of columns into account, but with so few samples left over it jumps about: 0.11 with 30 sites, 0.67 with 35.

## Step: Are these the numbers of the course?

All 27 numbers that we compare agree.

## Exercises

1. Which measurement goes most closely with `lcavol`?
2. How much of the variance of age do `gleason` and `pgg45` explain together?
3. With 37 samples, how many sites fit any age perfectly?

## Common mistakes

- **Praising a high R squared.** Ask first how many columns it took, and test the model on new samples.
- **Dropping both of two like measurements.** Together they look useless, though each alone is not.
- **Looking only at pairs.** 5,000 sites have 12.5 million pairs. Nobody can look at them all, and some are alike by chance.
