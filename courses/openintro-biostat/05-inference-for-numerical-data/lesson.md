# Is the difference between groups real?

**The question.** Swimmers are faster in a wetsuit. Sheep recover better with stem cells. Newborns of
smokers weigh less. Which of these differences are more than chance?

**Why it matters.** Comparing groups is the everyday work of biology and medicine: treated and
untreated, before and after, one genotype and another. The right test depends on how the data were
collected, and the wrong one can hide a clear effect.

**The goal.** Follow the fifth chapter of OpenIntro's biostatistics book: t-tests for one mean, for
pairs and for two groups, the size a study needs, and ANOVA for more than two groups.

## What you will learn

- When the t-distribution replaces the normal one.
- How to tell paired data from two separate groups, and why it matters.
- How a hidden third variable can make a difference appear.
- How many patients a study needs to find an effect.
- How ANOVA compares many groups at once, and how to test pairs of them fairly afterwards.

## Data

| File | What it holds |
|---|---|
| `swim.csv` | Speeds of 12 swimmers, in a wetsuit and in a swimsuit |
| `stem_cell.csv` | Heart pumping capacity of 18 sheep before and after treatment |
| `births.csv` | 150 newborns in North Carolina, and whether the mother smoked |
| `dds.discr.csv` | 1,000 people with disability support in California |
| `famuss.csv` | Genotype and gain in arm strength of 595 people |
| `toy_anova.csv` | Six made-up groups |
| `climate70.csv`, `hsb2.csv`, `gifted.csv`, `friday.csv`, `prison.csv` | Pairs: hot days in two years, two test scores, two parents, two Fridays, before and after |
| `diamonds.csv`, `chickwts.csv`, `fuel_eff.csv`, `survey.csv`, `gss2010.csv`, `china.csv` | Groups: diamonds, chicks, cars, students, workers, parents |

## Step: Swap the normal curve for t.

A test divides by the standard error, and the standard error uses the sample's own SD. In a small
sample that SD is itself uncertain. The **t-distribution** allows for this with thicker tails (blue, beside the
normal curve, dotted).

Its shape depends on the **degrees of freedom**, df = n − 1. With 30 or more it is nearly normal.

The table gives the value of t that leaves 5%, 2.5% and so on in the upper tail. For a 95% interval with 18 df take
2.10, where the normal curve has 1.96.

The two shaded plots read it the other way. Below −2.10 lies 2.5% of the curve with 18 df. Beyond 1.65 on both sides
lies 11.5% of the curve with 20 df.

A computer finds the exact value for any df, so you can always use t, for large samples too.

## Step: Estimate a mean from a small sample.

**Dolphins.** The muscles of 19 Risso's dolphins from Taiji, Japan, held 4.4 µg of mercury per gram on average,
SD 2.3. The 95% interval is 4.4 ± 2.10 × 2.3 / √19 = 3.29 to 5.51.

**White croaker.** 15 fish had a mean of 0.287 ppm, with a 90% interval of 0.256 to 0.318. Against the limit of 0.50 ppm,
t = −11.96 and p is far below 0.001: this species has *less* mercury than the limit.

**New Yorkers.** 25 of them slept 7.73 hours on average. Is that less than 8? One-sided, p = 0.046: just enough
evidence at 0.05. The 90% interval, which matches this test, ends at 7.99, just below 8.

Small samples need more care: look for strong skew and outliers, because t assumes that the
population is roughly normal.

## Step: Compare each swimmer with themselves.

Twelve swimmers swam 1500 m twice, in a wetsuit and in a swimsuit, in random order. The data are **paired**: each speed in one
suit belongs to one in the other.

Take the difference for each swimmer. Now it is one sample, tested against 0. Every
swimmer was faster in the wetsuit, by 0.0775 m/s on average: t = 12.32, p = 0.00000009.

The 95% interval is 0.064 to 0.091 m/s.

## Step: Compare two separate groups.

After a heart attack, 9 sheep received embryonic stem cells and 9 others an inert material. No sheep in one group
belongs to a sheep in the other: the groups are **independent**.

The standard error of a difference of two means takes both SDs: √(s₁²/n₁ + s₂²/n₂). This is **Welch's t-test**.

Hearts gained 3.50% with stem cells and lost 4.33% without: a difference of 7.83, with a 95% interval of 3.58 to
12.08 and p = 0.0017. The sheep were assigned at random, so the stem cells are the likely cause.

The df, 12.23, come from a long formula. By hand, take the smaller n minus 1, here 8. The interval becomes a little
wider: 3.33 to 12.34. (The book prints 3.38 to 12.38, an arithmetic slip.)

## Step: Compare birth weights.

Newborns of 100 nonsmokers weighed 7.18 lbs on average, those of 50 smokers 6.78. Both histograms are skewed, but the samples are large enough.

With t = 1.50 and p = 0.138 the difference could be chance. The interval, −0.13 to 0.93 lbs, says more: it holds 0, but
also a difference of almost a pound. The study is too small to settle the question, so don't conclude that smoking is harmless.

(The book's table swaps the two SDs: 1.43 belongs to the nonsmokers and 1.60 to the smokers. That is why it shows both
1.54 and 1.49 for t.)

## Step: Keep pairs together.

What if you forget that the swimmers are paired? The difference stays the same, 0.0775 m/s, but p becomes 0.185 in place of 0.00000009.

Fast swimmers are fast in both suits. An unpaired test counts these differences *between* swimmers as noise, and its
standard error is nine times as large.

The computer does not warn you. Only you know how the data were collected.

## Step: Look for discrimination in disability support.

The first lesson of this course looked at support for people with disabilities in California. White non-Hispanic
people receive far more on average than Hispanic people. Money is skewed, so the test uses its logarithm:
t = −10.11, p < 0.001.

But older people need more support, and the white non-Hispanic group is older. Within an age cohort the difference is gone:

| Ages | Hispanic | White non-Hispanic | p |
|---|---|---|---|
| 13–17 | $3,955 | $3,904 | 0.75 |
| 22–50 | $40,924 | $40,188 | 0.51 |

Age is a **confounder**. A tiny p-value says that a difference is not chance. It does not say what causes it.

If you have good reason to believe that both groups have the same SD, you can estimate it from both together: the **pooled**
SD. For the sheep it changes little (t = 4.007 with 16 df). Usually you can't be sure, so Welch's test is the safer choice.

## Step: Plan a study with enough power.

A new drug should lower blood pressure by at least 3 mmHg more than the old one. The SD among patients is about 12.
How many patients does the trial need?

1. With 100 patients in each group the standard error is 1.70. If the drugs are equal, the difference follows the blue curve.
2. The test rejects H₀ beyond ±1.96 standard errors, or ±3.33 mmHg (dotted).
3. If the drug really is better by 3 mmHg, the difference follows the red curve. Only the shaded 42% lies in the rejection region.

That share is the **power**: the probability of finding an effect that is there. A trial with 42% would more likely fail than succeed.

With 500 per group it is 98%, more than needed, and more patients than necessary would take an untested drug. Most studies
aim for 80 to 90%.

For 80%, the two curves must lie 1.96 + 0.84 = 2.8 standard errors apart. Solving for n gives

n = 2 × 12² × (1.96 + 0.84)² / 3² ≈ 251.

Unrounded it is 251.16, so take 252; the t-distribution gives 252.13, so 253. (With 251 per group the power is 79.97%, not the 85% that the book
prints.) The last plot shows how little is gained beyond 300.

The table adds two of the book's exercises: a survey needs 305 people for each version, a fertilizer trial 118 plots for each kind.

## Step: Compare several groups at once.

Look at the six made-up groups. I, II and III have the same means as IV, V and VI, but more spread. Only on the right do
the means clearly differ. **Analysis of variance** (ANOVA) makes that comparison: the variation *between* groups divided by the
variation *within* them.

F = MSG / MSE

The FAMuSS study asked whether a variant of the gene ACTN3 is linked to gain in arm strength. The mean gain is 48.9% for
genotype CC, 53.2% for CT and 58.1% for TT.

Check the conditions first. The boxes show a similar spread. The Q-Q plots bend upwards, a moderate right skew, which samples of
this size can bear.

F = 3521.6 / 1090.0 = 3.231. With 2 and 592 df, p = 0.040 (the blue tail): the means are not all the same.

## Step: Find out which groups differ.

ANOVA does not say *which* means differ. That takes a test for each pair. But every test at 0.05 has its own chance of a false
alarm, and with many tests one becomes likely.

The **Bonferroni correction** divides 0.05 by the number of tests. For three pairs, compare p with 0.0167. Or
multiply each p by 3 and compare with 0.05, as most programs do.

| Pair | p | p × 3 |
|---|---|---|
| CC and CT | 0.179 | 0.537 |
| CC and TT | 0.011 | 0.034 |
| CT and TT | 0.144 | 0.433 |

Only CC and TT differ. All three tests use the SD shared by all groups, 33.02.

Don't pick the two most different groups and test only those. Choosing after looking is **data fishing**.

## Step: Practise on pairs.

Now the book's exercises. Before you read on, decide for each: what is the pair?

- **Hot days** at 197 weather stations: 2.9 more days above 90 °F in 2018 than in 1948, 90% interval 0.9 to 4.9.
- **Reading and writing** scores of 200 students: p = 0.39, no evidence of a difference.
- **Parents' IQ** of 36 gifted children: mothers score 3.4 points higher, p = 0.0099.
- **Friday the 13th**: 1,836 fewer cars than on the 6th (p = 0.0008), yet 3.3 more admissions after accidents
  (p = 0.042). With six pairs of dates that is weak evidence, and no reason to stay at home.
- **Three treatments of prisoners**: none changes the score significantly on its own (p = 0.08, 0.20, 0.18).

## Step: Practise on two groups.

- **Diamonds** of 1 carat cost $12.30 more per point (0.01 carat) than those of 0.99 carat, p = 0.007.
- **Chicks** weigh 59 g more on linseed than on horsebean (p = 0.007), and 77 g more on casein than on soybean
  (p = 0.004). The feed was assigned at random, so it is the likely cause.
- **Cars** with manual gears drive 3.7 miles more per gallon in the city, p = 0.002. On the highway the 98%
  interval is 1.5 to 8.4. Nobody assigned gears at random: these cars may also be smaller.

The diamonds and cars are random samples the authors drew. The code lists their rows, so that you get the same ones.

## Step: Practise on several groups.

| Question | F | p |
|---|---|---|
| Chick weight by feed | 15.365 | < 0.0001 |
| GPA by major | 0.215 | 0.81 |
| Work hours by degree | 2.189 | 0.068 |
| Child care hours by schooling | 1.259 | 0.28 |
| Drop in score by treatment | 3.334 | 0.046 |

The treatments of the prisoners do differ from each other. After Bonferroni only treatments 1 and 3 do, p = 0.045.
Compare that with the step on pairs, where no treatment on its own was significant.

(For GPA the book prints F = 0.185, computed from rounded values.)

## Common mistakes

- **Ignoring pairs.** The wetsuits' clear effect vanished.
- **Pairing what is not a pair.** Equal numbers in two groups don't make them pairs.
- **Reading "not significant" as "no difference".** Look at the interval, and at the power.
- **Testing every pair at 0.05** when there are many.
- **Planning the study after collecting the data.** A sample that is too small can't be repaired.
- **Calling a difference a cause** when the groups were not assigned at random.

## Your own data

Start with the design. One value per subject in separate groups: `ttest(a, b)`. Two values per subject:
`ttest_paired(a, b)`. More than two groups: `anova(groups)`, then `pairwise_ttest(groups, {variance: "pooled", adjust: "bonferroni"})`.
Plot the values first. For a study to come, `power_t_test(difference / sd)` gives the size of each group.

`pairwise_ttest` takes the SD from the two groups of each pair, not from all groups as in this lesson.

## Exercises

1. A 99% confidence interval for a sample of 12: what is the critical value of t?
2. For 171 pairs of women with breast cancer and healthy women, the blood level of DDE differs by 2.7 ng/mL on average,
   SD 15.9. What is the two-sided p-value?
3. How many patients per group would the blood pressure trial need for 90% power, by the normal formula?
