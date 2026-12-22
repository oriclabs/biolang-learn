# Did the drug work, or was it luck?

**The question.** 21 of 52 patients with advanced melanoma responded to a new pair of drugs. Earlier drugs helped 30% or fewer.
Is 40% better, or did these doctors have a lucky group?

**Why it matters.** Much of medicine is counted, not measured: cured or not, ill or healthy, dead or alive. Counts have their own
tests, and with small counts the usual ones fail.

**The goal.** Follow the last chapter of OpenIntro's biostatistics book: test one proportion, compare two, look for a link in a
table of counts, and learn what a study that starts from the patients can and cannot say.

## What you will learn

- How sure you can be of a percentage, and how many people you must ask.
- What a chi-square test compares, and how to see which cells cause the result.
- What to do when counts are small.
- The difference between a relative risk and an odds ratio, and when only one of them is allowed.

## Data

| File | What it holds |
|---|---|
| `famuss.csv` | Race and genotype of 595 volunteers, the FAMuSS study |
| `LEAP.csv` | 530 children who ate or avoided peanuts, and whether they became allergic |
| `prevend.samp.csv` | Statin use and education of 500 adults, the PREVEND study |

The other tables are small. The book prints them, and they stand in the code.

## Step: Estimate one proportion.

A proportion is an average of zeros and ones. With enough people it is nearly normal, and its standard error is

√(p × (1 − p) / n)

For the melanoma patients that gives 40%, with a 95% interval from 27% to 54%. The interval is wide: 52 patients are not many. It
contains 30%, but just barely.

**When is n large enough?** Expect at least 10 successes and 10 failures. Here there are 21 and 31.

A random poll of 1,042 New Yorkers gives a much narrower interval, 80% to 84%. The patients of a trial are not a random sample at all. They were well enough to travel and
willing to try. The interval says nothing about that.

## Step: Test one proportion.

Ask how many standard errors the estimate is from the value under the null hypothesis. Use *that* value in the standard error, not the estimate.

- Surgery: 80 of 120 patients live five years, against 60% in the country. z = 1.49, p = 0.14. No clear difference. (The book rounds 0.667 to 0.67 first, and gets 1.57 and 0.12.)
- Melanoma: more than 30%? z = 1.63, one-sided p = 0.051. The trial had set its limit at 0.10, so this counts as evidence.
- Active adults: 76 of 135, more than half? p = 0.07. Not shown.

A two-sided test of the melanoma data gives 0.102, just above the limit. Choose the side *before* you see the data.

## Step: Use exact probabilities when counts are small.

Avastin shrank the tumour of 24 of 85 patients, when earlier drugs did so for 5%. Under that null hypothesis only 4.25 successes are
expected, too few for a normal curve. So add up the binomial probabilities themselves: p = 5 × 10⁻¹².

A consultant had 3 complications in 62 liver donations, where 10% is usual. The plot shows what luck alone gives. The red bars, 0 to 3, add up to 0.12. Her record could be luck.

`binomial_test` works for any number of patients. Use it when you are in doubt.

## Step: Choose how many to ask.

Turn the margin of error around:

n = (z / margin)² × p × (1 − p)

If you have no idea of p, take 0.5. It asks for the most people. For ±10 points you need 97 patients, for ±4 points on the approval of Congress (19%) 370 people.

A quick rule for 95%: n = 1 / margin². It gives 100 instead of 97.

## Step: Compare two proportions.

The order of two sentences in a poll changed support for a health law by 13 points, 90% interval 9 to 17.

In Canada 89,835 women had either yearly mammograms or physical exams for five years. After 25 years 500 and 505 of them had died of breast cancer. z = −0.16, p = 0.87. No
difference to be seen, and with so many women the interval is narrow: −0.15 to +0.13 percentage points.

For a test, both groups share one pooled proportion, because the null hypothesis says they are the same. For an interval, each keeps its own.

## Step: Count what you would expect.

The same question, asked of a table: does the outcome depend on the group? If not, each cell should hold

row total × column total / grand total

For mammograms the expected counts are nearly the ones seen. For infants with HIV they are not. Of 147 on nevirapine, 60 failed, and 44.6 were expected.

**Chi-square** adds up (seen − expected)² / expected over all cells: 0.03 for the mammograms, 15.7 for HIV.

## Step: Turn chi-square into a p-value.

Its curve depends on the degrees of freedom, (rows − 1) × (columns − 1). A bigger table has a bigger chi-square by luck alone. Only the right tail counts,
because every kind of difference makes chi-square larger.

For the mammograms almost the whole curve is to the right: p = 0.87. For a 2 × 2 table, chi-square is z squared, and the p-value is the same.

**Two answers for one table?** Many programs subtract half a person from each difference in a 2 × 2 table, Yates' correction. For HIV that gives 14.7
instead of 15.7. The book shows both without saying why. Say which one you used.

## Step: See which cells stand out.

A small p-value says that something is linked, not what. The **residual** of a cell does: (seen − expected) / √expected. Look at those beyond 2.

- Race and genotype at *ACTN3*: chi-square 19.4, p = 0.013. The cell that stands out is African Americans with CC: 16 seen, 7.9 expected.
- Peanuts: 36 of the children who avoided them became allergic, and 5 of those who ate them. Their residuals are 3.5 and −3.4. Eating peanuts early protects.

## Step: Add up the tables: Fisher's exact test.

16 patients with a stubborn gut infection got an infusion of donor faeces, and 13 were cured. Of 13 patients on the usual antibiotic, 4 were cured. One expected count is
above 9, but none reaches 10.

Keep the totals of the table fixed. Then the number cured with an infusion decides everything else, and its probability is that of drawing without replacement (lesson 3). The plot shows all possible
tables. Add the ones that are no more likely than the one seen, red here: 13 to 16 on the right, 4 and 5 on the left. That is p = 0.0095.

## Step: Test counts against a model.

Chi-square can also compare one row of counts with proportions you bring along. The degrees of freedom are the number of groups minus 1.

- Do the volunteers of the FAMuSS study look like the United States? No: 440. There are 55 Asian volunteers, and 6 were expected.
- Do the seedlings of a cross follow Mendel's 1:2:1? Chi-square 11.6, p = 0.003. But the study looked at about 250 places in the genome, and so had set its limit at 0.0001. By that rule there is no evidence.

A large p-value doesn't prove the model. It only says that these counts don't contradict it.

## Step: Start from the cases.

A lung condition of newborns strikes 1.9 in 1,000. Among 1,000 births you would see none at all 15% of the time. So researchers began at the other end: 337 mothers of ill babies and 836 of healthy
ones. How many had taken an antidepressant, an SSRI, late in pregnancy? 14 and 6. Fisher's p = 0.0001.

**You can't compute a risk here.** 29% of the babies in the study are ill, because the researchers chose it so. But the **odds ratio** comes out the same from either side:

(14 × 830) / (6 × 323) = 6.0

For a rare disease the odds ratio is close to the relative risk. So the risk is about 6 times as high. (The book says "600% more likely". Six times as high is 500% more.) And 6 times a very small risk is still small.

In the HIV trial the groups were chosen by treatment, so both are allowed. The relative risk of failure is 2.1, the odds ratio 2.9. They differ because failure was not rare. The difference is 21.5 points. (The book has 12, from a slip in the subtraction.)

## Step: Practise on one proportion.

- **Polls.** An interval that stays above the dashed line shows a majority. The margin for 1,000 people is about 3 points.
- **It is about everyone.** You know exactly what the *sample* thinks. The interval is for the population.
- **Unusual samples.** 12% vegetarians, where 8% is usual, is not surprising among 125 students (p = 0.10), but it is among 250 (p = 0.02).
- **Contraceptive pills.** 6 of 50 women, where 5% is usual: only 2.5 are expected, so the exact test, p = 0.04.
- **Cost.** To know a share within 2 points at 98% takes 3,383 people. At 20 dollars each that is 67,660 dollars.

## Step: Practise on two proportions.

- **Remdesivir.** 65% improved with the drug, 58% with a placebo. The interval runs from −6 to +21 points. The trial can't tell.
- **Sleep.** 8.0% of Californians and 8.8% of Oregonians sleep too little, p = 0.09. If there is a difference after all, we made a type 2 error.
- **Vitamins and autism.** 44% of the mothers of children with autism took no vitamins, and 31% of the others, p = 0.003. This was a survey, not an experiment. "Vitamins may ward off autism" goes too far.
- **Diabetes and work.** 1.5% against 2.5%, p far below 0.0001. With 50,000 people even a small difference is significant. Whether it matters is another question.
- **Before and after.** The same students asked twice are not two independent groups. `mcnemar_test` is made for that.

## Step: Practise on tables.

- **Quitting smoking.** 40 of 150 with a support group, 30 of 150 without. p = 0.17.
- **A parasitic worm.** Three drugs clear it in 52 of 54 people, two drugs in 31 of 55. p = 0.000007.
- **Statins and education.** People with only primary school use more than expected, those with a university degree fewer. p = 0.00027. (The book prints 0.0027.) They are also older, so remember lesson 7.
- **Coffee.** Depression is a little rarer with more coffee, p = 0.0003. Nobody was told how much to drink.
- **Claims.** Too many of the medium-sized ones are refused.

## Step: Practise on small counts, models and cases.

- **Tuberculosis.** None of 54 diabetic patients stopped treatment, and 54 of 1,180 others did. Only 2.4 were expected, so Fisher: p = 0.17.
- **Anxiety.** 12 of 17 frightened people want company, 4 of 13 calm ones. Fisher p = 0.06.
- **Barking deer.** They avoid woods, grass and deciduous forest, and feed elsewhere. Chi-square 284.
- **Blood thinners.** A trial, so use the relative risk: survival is 1.6 times as likely. The odds ratio, 1.9, sounds better than it is.
- **Asthma.** 2.0% of children on farms and 4.2% of others. A register of all births, so a relative risk is allowed: 0.47. Asthma is rare enough that the odds ratio is nearly the same, 0.46.
- **Green tea.** Odds ratio 1.08, p = 0.80. No link.

## Common mistakes

- **Chi-square on percentages.** It needs counts. 40% of 10 and 40% of 1,000 are not the same evidence.
- **Counting a person twice.** Each one belongs in one cell.
- **A relative risk from cases and controls.** The researchers chose how many were ill. Use the odds ratio.
- **Reading an odds ratio as a risk.** "Odds 2.9 times as high" is not "2.9 times as likely", unless the outcome is rare.
- **"p = 0.17, so there is no difference."** You didn't find one. Look at the interval to see how large it could still be.

## Your own data

Have the counts? `proportion_test(21, 52, {p: 0.3})` for one group, `proportion_test([60, 27], [147, 140])` for two, `binomial_test` when counts are small, and
`chi_square_contingency` or `fisher_exact` for a table. Like R, `proportion_test` corrects for continuity and gives Wilson's interval, which is better than the simple one when n is small. Add `{correct: false}` for the numbers here.

## Exercises

1. You want to know the share of patients who miss an appointment, within 5 points at 95%, and have no idea what it is. How many must you look at? And within 2.5 points?
2. 20 of 100 people with a treatment improve, and 10 of 100 without. What are the relative risk and the odds ratio?
3. Mendel counted 5,474 round peas and 1,850 wrinkled ones, and expected 3 to 1. What are chi-square and p?
