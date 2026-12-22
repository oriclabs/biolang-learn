# Is this result unusual?

**The question.** In a Chicago neighbourhood 20% of adults smoke. A sample of 400 people finds only
59 smokers. Is that just chance, or a sign that something is different?

**Why it matters.** Whether 12 of 20 patients responding to a drug is remarkable, whether a blood
pressure of 140 is high at 65, whether a week with two heart attacks is odd: each asks how far a
result lies from what chance alone gives. A distribution answers with a number.

**The goal.** Follow the third chapter of OpenIntro's biostatistics book: random variables with
their mean and spread, then the binomial, normal, Poisson, geometric, negative binomial and
hypergeometric distributions, and last two variables that move together.

## What you will learn

- What a random variable is, and how to compute its expected value and standard deviation.
- How to choose a distribution from the way the data arise.
- How to turn a value into a Z-score, and a Z-score into a probability and back.
- When a normal curve stands in well for a binomial, and when it fails.
- How to check whether data are close to normal.
- What joint, marginal and conditional distributions and a correlation say about two variables.

## Data

| File | What it holds |
|---|---|
| `fcidMHeights-data.R` | Heights of 100 men, in cm |
| `normalExamples-data.R` | Three samples drawn from a normal distribution: 40, 100 and 400 values |
| `normalQuantileExer-data.R` | Four data sets to judge by eye |
| `pokerNormal.R` | A poker player's winnings on 50 days |
| `nba_heights.csv` | Heights of 435 NBA players in the 2008-9 season |

The `.R` files are the book's own. The programs read the numbers out of them as text and never run
them. All other numbers are few and stand in the code.

## Step: Count heads in three tosses.

A **random variable** gives a number to each outcome of a random process. Toss a coin three times
and let X be the number of heads. The first plot lists the 8 outcomes; one has no head, three have
one, three have two and one has three. So X is 0, 1, 2 or 3 with probabilities 1/8, 3/8, 3/8, 1/8.

With a coin that lands on heads 70% of the time the outcomes are no longer equally likely, and
three heads has probability 0.343.

The same idea describes a trial. If a drug helps 20% of patients, the number who respond among 20
has the distribution in the last plot. Twelve or more would happen by chance once in 10,000 trials.

## Step: Find the expected value and the spread.

The **expected value** E(X) is the mean over endless repeats: each value times its probability,
added up. The **variance** does the same with squared distances from the mean, and the **standard
deviation** (SD) is its square root. For three tosses E(X) = 1.5 and SD = 0.866.

An employee pays $948 a year in premiums and $20 for each visit to a doctor. With 1, 3, 4 or 8
visits, the expected cost is $1,010 with an SD of $39.45.

Two rules carry far:

- E(X + Y) = E(X) + E(Y), always. With a partner's $980 the couple expects $1,990.
- Var(X + Y) = Var(X) + Var(Y), **only if X and Y are independent**. The SD is then $40.64. The
  last step drops that assumption.

Add variances, never standard deviations.

## Step: Count successes with the binomial distribution.

In Milgram's experiments about 35% of people refused to give the strongest shock. How many of n
people refuse? The **binomial distribution** answers when

1. the trials are independent,
2. their number n is fixed,
3. each ends in success or failure, and
4. the probability p of a success is the same every time.

One success among four trials can come first, second, third or last: `choose(4, 1)` = 4 orders. The
probability is the number of orders times the probability of one: 4 × 0.35 × 0.65³ = 0.38.

`dbinom` gives the probability of exactly k successes, `pbinom` of k or fewer. The mean is np and
the SD √(np(1 − p)): of 40 people 14 are expected to refuse, give or take 3.

"At least one" is easiest through its complement. Among 5 smokers who each have a 30% risk of a
lung condition, the chance that at least one gets it is 1 − 0.7⁵ = 0.83.

## Step: Compare scores with the normal distribution.

Many measurements pile up symmetrically around a middle. The **normal distribution** is that bell,
fixed by its mean and SD. The plots show two with the same shape: stretched and moved, one becomes
the other. The bars are 100,000 simulated values.

A **Z-score** counts how many SDs a value lies above the mean: Z = (x − mean) / SD. It makes
different scales comparable. Student A has 1800 on the SAT (mean 1500, SD 300), student B 24 on the
ACT (mean 21, SD 5). Z is 1.0 for A and 0.6 for B, so A did better.

A systolic blood pressure of 140 is Z = 1.43 for people around 30, but only 0.10 for those over 60.

## Step: Turn areas into probabilities.

The area under the curve to the left of a value is the share of people below it, its
**percentile**. `pnorm` gives that area and `qnorm` goes back from an area to a value. Three
patterns cover every question:

- Below a value: `pnorm(1800, 1500, 300)` = 0.8413.
- Above it: 1 minus the area below. An SAT score of 1630 or more: 1 − 0.6676 = 0.3324.
- Between two values: subtract. Men of 69 to 74 inches: 0.8873 − 0.3809 = 0.5063.

Draw the curve and shade the area first; it catches most mistakes.

The **68-95-99.7 rule** says how much lies within 1, 2 and 3 SDs of the mean. Beyond 4 SDs lies 1
in 15,787, both ends together.

The book rounds Z to two decimals for its printed table, so it gets 0.3336, 0.5048 and an SAT
score of 1995 for the 95th percentile, where the exact answers are 0.3324, 0.5063 and 1993. Its
"1 in 30,000" for 4 SDs is one end of the curve alone.

## Step: Approximate a binomial with a normal.

As n grows, a binomial takes the shape of a normal curve, even with p = 0.1. The usual rule: np and
n(1 − p) are both at least 10.

Now the opening question. Of 400 people 80 smokers are expected, with an SD of 8. The probability of
59 or fewer is 0.0041 exactly and 0.0043 with the normal curve. A sample from a population with 20%
smokers would almost never look like this, so 20% is probably wrong for the place sampled, or the
sample is not a random one.

The curve fails for narrow ranges. For 69 to 71 smokers the exact answer is 0.0703, but the area
from 69 to 71 only 0.0457. The plot shows why: three bars, each 1 wide, against a strip 2 wide.
Starting half a unit earlier and ending half a unit later, the **continuity correction**, gives
0.0687. (The book's 0.0476 again comes from its rounded table.) A computer gives the exact binomial
at once, so prefer that.

## Step: Check whether data are normal.

Many methods assume data that are nearly normal. Two plots help to check it:

- a histogram with the normal curve of the same mean and SD, and
- a **normal probability plot**, or Q-Q plot: each value against the place it would have if the data
  were normal. Normal data follow the line.

The three simulated samples show what to expect. They *are* normal, yet the one with 40 values
wanders; with 400 it hugs the line.

| Data | What the plots say |
|---|---|
| Heights of 100 men | Close to normal; the steps come from rounding |
| NBA players | Skewed to the left: the tallest are not as tall as a normal curve predicts |
| Poker winnings | Far from normal: a few very large values |
| Data 1 | A few values far below the line: outliers |
| Data 2 | Fairly close, with a slight bend in the upper end |
| Data 3 | Normal: 500 values on the line |
| Data 4 | Only 15 values, and they bend away: skewed to the right |
| Exam scores, women's heights | Close enough, for samples of 20 and 25 |

In the plots named First and Second, two skewed sets: the first bends up at the right end, a long
tail to the right. The second falls below the line at the left, a long tail to the left.

The table also gives the correlation of the points in each plot. It is a help, not a verdict: 0.984
for the NBA players is lower than 0.985 for the 20 exam scores, but with 435 values the bend is real.

## Step: Count rare events with the Poisson distribution.

Around New York City about 4.4 people a day enter hospital with a heart attack. The number of events
in a large population over a fixed time, each independent of the others, follows a **Poisson
distribution**. It needs only the rate λ. Its mean is λ and its SD √λ.

The plot simulates a year. For another length of time scale the rate: a week has 4.4 × 7 = 30.8.
Two heart attacks in a week then has probability 2 × 10⁻¹¹. If it happened, look for a fault in the
records.

Rates of disease work the same way. Childhood leukemia (ALL) has 30 new cases per million children a
year. With 63.8 million children in the United States in 2010, about 9,572 cases are expected in
five years.

## Step: Wait for a success.

The binomial fixes the number of trials and counts successes. These turn it around:

- The **geometric** distribution: the trial with the *first* success. The first person who refuses
  the shock is the third with probability 0.65² × 0.35 = 0.148. The mean wait is 1/p = 2.86 people.
- The **negative binomial**: the trial with the *k-th* success. A lab needs four good RNA
  extractions, and each works 80% of the time. The last must be a success, which leaves 10 orders
  for a fourth success at attempt 6: 10 × 0.0164 = 0.164. Five attempts are enough with probability
  0.74.

Programs count differently. BioLang and R count the *failures* before the success, so the third
person is `dgeom(2, 0.35)`. Python's scipy counts all trials for the geometric, `geom.pmf(3, 0.35)`,
but failures for the negative binomial.

To choose, ask what is fixed. A hospital has a heart attack on 70% of days. "Three of the next seven
days" is binomial (0.097), "the second such day is the fourth day" negative binomial (0.132), "the
first is the fifth day" geometric (0.006).

## Step: Sample without replacement.

Of 9 deer 4 are marked, and 3 are caught at once. Each catch changes what is left, so the trials
are not independent. The **hypergeometric distribution** counts samples instead: 40 of the 84
possible ones hold exactly one marked deer, 0.476. Putting each deer back would give the binomial's
0.412.

Ecologists turn this around to count animals. Mark 50 deer; if later 5 of 40 caught are marked, an
eighth of the herd is, so it has about 400.

When the sample is a small part of the population, the two distributions nearly agree.

## Step: Study two variables together.

The **joint distribution** holds the probability of each pair of values: here the yearly costs of an
employee and of a partner. Row and column totals are the **marginal distributions**. A row divided
by its total is a **conditional distribution**: when the employee pays $968, the partner pays $988
with probability 0.40; when the employee pays $1,028, with 0.80.

These differ, so the costs are not independent. Their **correlation** is 0.217, and then

Var(X + Y) = Var(X) + Var(Y) + 2 × correlation × SD(X) × SD(Y).

The couple's SD is $42.66 rather than $40.64. (The book has 42.69, from a rounded 0.22.) For X − Y
the last term is subtracted.

The book's practice table, X = 1 or 4 and Y = 1 or 2, gives a correlation of −0.408 and an SD of
1.73 for X − Y. The book prints −0.0208 and 1.56, which do not follow from its table.

Correlation can matter a lot. If the four parts of the MCAT exam were independent, the total would
have an SD of 6.05. It is 10.6, since students good at one part tend to be good at the others.

## Common mistakes

- **Using the binomial when p changes.** Drawing without replacement from a small group calls for
  the hypergeometric.
- **Taking `pbinom(k)` for "fewer than k".** It includes k. "At least k" is `1 - pbinom(k - 1, n, p)`.
- **Adding standard deviations.** Add variances, and only without the correlation term if the
  variables are independent.
- **Mixing up trials and failures** in `dgeom` and `dnbinom`. Check with a small case you can count.
- **Calling every bell-shaped histogram normal.** Look at the ends in a Q-Q plot.

## Your own data

Put your values in place of `scores` and run the step on normal data: `fitted` needs the start, width
and number of the bins, `qq_plot_of` only a label. For counts, ask first what is fixed: the number of
trials (binomial), the number of successes (negative binomial) or the time (Poisson).

## Exercises

1. A side effect strikes 1 in 1,000 patients. How likely is at least one case among 2,000 patients?
   Compare the binomial with a Poisson whose rate is the expected number.
2. Between which two heights do the middle 95% of men lie, with a mean of 70 and an SD of 3.3 inches?
3. A clinic has 200 patients, 15 of them with a rare variant. How likely is it that a random sample
   of 20 has none?
