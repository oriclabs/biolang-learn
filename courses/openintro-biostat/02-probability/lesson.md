# What does a positive test mean?

**The question.** A mammogram finds 89 of 100 breast cancers and wrongly alarms 7 of 100 healthy
women. A woman's mammogram is positive. How likely is it that she has cancer?

**Why it matters.** Most people, and many doctors, answer with something near 89%. The right
answer is about 4%, and it follows from a few rules of probability. The same rules say what a
child of two carriers may inherit, and how likely a false alarm is among 150 drug tests.

**The goal.** Follow the second chapter of OpenIntro's biostatistics book: from rolling a die,
through distributions and independent events, to conditional probability and Bayes' theorem.

## What you will learn

- What a probability is, and how a proportion settles near it.
- How to combine events with *or*, *and* and *not*.
- What a distribution and a density curve are, and why areas under the curve are probabilities.
- When probabilities may be multiplied.
- How P(A | B) differs from P(B | A), and how Bayes' theorem leads from one to the other.
- How to read and draw a tree of probabilities.

## Data

| File | What it holds |
|---|---|
| `fdicHistograms.rda` | The heights of 3,000,000 US adults, counted in bins of 0.5 cm, and a density curve of them |

The other numbers are few and stand in the code: births by weight from a report of the US Centers
for Disease Control and Prevention (CDC), and the book's figures on diabetes, tests and cats.

## Step: Roll a die 100,000 times.

The **probability** of an outcome is the proportion of times it would occur if the random process
were repeated without end. For a fair die, a 1 has probability 1/6, or 0.1667.

Ten rolls here give one 1, a proportion of 0.1. After 1,000 rolls it is 0.18, and after 100,000 it
is 0.1672. This settling is the **law of large numbers**. The dashed line of the plot is 1/6.

A computer's random numbers come from a formula. The program uses a short one written out, with
the same start in every language, so that each rolls the same 100,000 faces.

## Step: Add the probabilities of events.

An **event** is a set of outcomes. A is rolling a 1 or 2, B a 4 or 6, D a 2 or 3.

- A and B share no outcome: they are **disjoint**, and P(A or B) = P(A) + P(B) = 0.667.
- A and D share the 2. Adding would count it twice, so subtract it once:
  P(A or D) = P(A) + P(D) − P(A and D) = 0.5.
- The **complement** of D is everything else: P(not D) = 1 − P(D) = 0.667.

Cards work the same way. Of 52 cards 13 are diamonds and 12 are face cards (J, Q, K), and 3 are
both. So 13 + 12 − 3 = 22 are either, a probability of 0.423.

## Step: List every outcome of two dice.

Two dice have 36 equally likely outcomes, and counting them gives the distribution of their sum. A
**distribution** lists all disjoint outcomes with their probabilities, which add up to 1. Seven is
the most likely sum: 6 of 36.

Complements save work. A sum of at least 4 is everything but a 2 or 3, so its probability is
1 − 3/36 = 0.917.

The square shows why independent probabilities multiply. The first die is 1 in 1/6 of the
outcomes (light), and in 1/6 of *those* the second is 1 too (dark): 1/6 × 1/6 = 1/36.

## Step: Describe birth weights with a distribution.

In 2010, 3,999,386 babies were born in the United States. Each group's share is the probability
that a baby picked at random falls in it. A weight from 2,500 to 4,999 grams has probability
0.917, and one under 1,000 grams 0.007.

## Step: Measure areas under a density curve.

A height can take any value, so a list of outcomes no longer works. With 3 million adults the bars
of a histogram can be narrow, and their tops approach a smooth **density curve**. The whole area
under it is 1, and the area between two heights is the probability of a height between them.

- Counting: 195,307 + 156,239 of 3,000,000 adults are 180 to 185 cm tall, or 0.1172.
- The area under the curve between 180 and 185 cm is 0.1170.

The chance of being *exactly* 180 cm is 0, as the area above a single point is. For three adults
picked at random, the chance that all are 180 to 185 cm is 0.1170³ = 0.0016, and that none is
0.8830³ = 0.689. (The book prints 0.1157 for the area; its own curve gives 0.1170.)

## Step: Multiply independent events.

Two events are **independent** if knowing one says nothing about the other. Then, and only then,
P(A and B) = P(A) × P(B).

A drug test wrongly accuses 1.2% of people who took nothing. Of 150 such people all are cleared
with probability 0.988¹⁵⁰, so at least one is accused with probability 0.836. Testing each accused
person again, with a different method that errs for 0.8%, leaves 0.012 × 0.008 = 0.000096.

Inheritance multiplies too, as a child gets one copy of a gene from each parent independently.
Cystic fibrosis (CF) needs two faulty copies (−). Two carriers (+ −) have an affected child with
probability 1/4, and a carrier with 1/2. For blood, two parents with AB have a child of group A
with probability 1/4, and two such children with 1/16.

To check for independence, compare P(A and B) with the product. Hearts and aces pass:
1/4 × 1/13 = 1/52, the ace of hearts.

## Step: Condition on age.

The probability of diabetes *given* an age is a **conditional probability**:

P(diabetes | age) = P(diabetes and age) / P(age)

It looks only at the people of that age. About 9.3% of all people had diabetes, but 0.2% of those
under 20 and 27.0% of those over 64. As the two differ, age and diabetes are not independent.

The order matters. P(diabetes | over 64) is 0.270, while P(over 64 | diabetes) is 0.385: the first
is about old people, the second about people with diabetes. Of the latter, 0.993 are 20 or older.
(The book has 0.989, from rounded numbers.)

High blood pressure and sex can be checked by the product: 18% of men and 15% of all people have
it. P(high and male) = 0.18 × 0.5 = 0.090 is not 0.15 × 0.5 = 0.075, so they are not independent.

## Step: Turn a test around with Bayes' theorem.

A test is described by what it does to people whose state is known:

- **Sensitivity**, P(positive | disease): 0.89 for a mammogram.
- **Specificity**, P(negative | no disease): 0.93.

A patient wants the reverse, P(disease | positive), the **positive predictive value** (PPV). It
also depends on the **prevalence**, how common the disease is: 0.0035 here. Bayes' theorem divides
the true positives by all positives:

PPV = sensitivity × prevalence / (sensitivity × prevalence + (1 − specificity) × (1 − prevalence))

It is 0.0427. Counting people makes it plain. Of 100,000 women 350 have cancer, and about 312 of
them test positive. Of the 99,650 without cancer about 6,976 do as well. So 312 of 7,287 positives
are real. In the tree the two ways to a positive test are green.

A positive result calls for a second test, not a diagnosis. A negative one is reassuring: the
**negative predictive value** (NPV) is 0.9996.

A prenatal blood test for trisomy 21 is much better (sensitivity 0.98, specificity 0.995), but the
condition is rare, 1 in 800. Its PPV is still only 0.197.

## Step: Case study: deaf and blind white cats.

White cats with blue eyes are often deaf. These are the numbers of the book, which assumes the
chances of blindness for the example:

| Blue eyes | Share of white cats | Deaf | Blind, if deaf | Blind, if hearing |
|---|---|---|---|---|
| none | 0.60 | 0.19 | 0.20 | 0.10 |
| one | 0.30 | 0.40 | 0.40 | 0.10 |
| two | 0.10 | 0.73 | 0.20 | 0.10 |

- **How many are deaf?** Add the ways to be deaf:
  0.6 × 0.19 + 0.3 × 0.4 + 0.1 × 0.73 = 0.307.
- **How many of the deaf are blind too?** 0.278. A cat that hears is blind with 0.10, so
  deafness and blindness are not independent. Of all white cats 0.155 are blind.
- **A cat is blind. Does it have two blue eyes?** Rather not: 0.112, close to the 0.10 of all white
  cats. The deaf have two blue eyes more often: 0.238.
- **A cat sees. Does it have one blue eye?** With 0.277.

Each answer adds the branches that fit and divides by all branches that match what is known. The
trees show two orders, hearing first and eyes first; both give the same answer.

## Step: Save the results.

The rolls, the events, the sums of two dice, the births, diabetes by age, the two tests and the
cats' eyes.

## Common mistakes

- **Swapping the condition.** P(positive | cancer) is 0.89, P(cancer | positive) 0.04.
- **Forgetting the prevalence.** The same test means more where the disease is common.
- **Multiplying dependent events.** Two relatives, or two uses of the same test, are rarely
  independent.
- **Adding events that overlap** without subtracting what they share.

## Your own data

1. Write down what is known: each probability, and what it is conditional on.
2. Draw the tree, starting with what comes first (the disease, then the test).
3. Multiply along the branches and add the ends that fit the question.
4. Check it with counts, such as 100,000 people.

## Exercises

1. A company tests 300 employees who took nothing with the first drug test. How likely is at least one false accusation?
2. What would a positive mammogram mean for women among whom cancer is ten times as common?
3. A white cat sees. How likely is it to be deaf?
