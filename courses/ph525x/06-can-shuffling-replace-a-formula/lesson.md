# Can shuffling replace a formula?

**The question.** The t-test relies on normal weights or large samples. What if you trust neither?

**Why it matters.** Many measurements have no known distribution, and for some statistics nobody has a formula. A **permutation test** needs neither. It takes chance from the data itself.

**The goal.** Follow the chapter on permutation tests: shuffle the names of the diets a thousand times, then try every possible split.

## What you will learn

- How shuffling the labels makes a null distribution.
- Why 1 is added to both counts.
- Why very small groups can never reach a small p-value.
- What a permutation test still assumes.

## Data

| File | What it holds |
|---|---|
| `femaleMiceWeights.csv` | Weights of 24 female mice, 12 on chow and 12 on high-fat food |

## Step: Read the weights.

The difference between the diets is 3.021 g once more. (The course's text speaks of 10 mice in each group here. There are 12.)

## Step: Shuffle the diets.

If the diet does nothing, the label "chow" or "high-fat" means nothing. Any mouse could have had any label. So mix all 24 weights, call the first 12 "chow" and the rest
"high-fat", and take the difference. Repeat it 1,000 times.

The histogram shows what chance does with exactly these mice. The red line is the real difference.

## Step: Count the larger differences.

50 of the 1,000 shuffled differences are further from 0 than the real one. The p-value is (50 + 1) / (1,000 + 1) = 0.0509.

Why add 1? The real order of the mice is one of the possible orders too. Without the 1 you could report a p-value of 0, and that is never
true: it only says that you did not shuffle often enough
([Phipson and Smyth, 2010](https://doi.org/10.2202/1544-6115.1585)).

The t-test gives 0.0530. Two very different ways agree, so the t-test's assumptions do no harm here.

## Step: Do it with 5 mice.

Pick 5 mice of each diet and repeat it. The difference is now 2.332 g, and 356 shuffled ones are larger: p = 0.357. The t-test gives 0.349. With 5 mice the difference is not
significant.

## Step: Try every split.

The course stops here, but with 10 mice you don't need chance at all. There are only 252 ways to choose 5 of 10. Try them all: 90 give a difference at least as large as the real one, so the **exact** p-value is 90 / 252 = 0.357.

This also shows a limit. Only two splits, the best one and its mirror image, can be the most extreme. So the p-value can never be smaller than 2 divided by the number of splits:

| Mice of each | Splits | Smallest p-value |
|---|---|---|
| 2 | 6 | 0.333 |
| 3 | 20 | 0.100 |
| 4 | 70 | 0.029 |
| 5 | 252 | 0.008 |
| 6 | 924 | 0.002 |

With 3 mice of each, no permutation test can fall below 0.05, however large the effect.

## Common mistakes

- **Reporting p = 0.** Add 1 to both counts.
- **Shuffling what can't be exchanged.** If mice share a cage or a day, shuffling destroys that structure and the p-value gets too small. Shuffle within cages, or
  shuffle whole cages.
- **Expecting a cure for tiny samples.** Three against three can't reach 0.05.
- **Shuffling too few times.** 1,000 are enough near 0.05, not for a p-value of 0.0001.

## Your own data

Put both groups in one list, `sample` it at its full length, and split it again. Any statistic will do: a median, a ratio, a correlation. For groups of up to about 10, `combinations(range(0, 2 * n), n)` lists every split.

## Exercises

1. Use the difference of the *medians* instead of the means for all 24 mice, with 1,000 shuffles from `set_seed(1, {generator: "R"})`. What is the p-value?
2. How many mice of each diet do you need at least, so that a p-value below 0.001 is possible?
