# Groups that cross

**The question.** Twelve people read the same 36 words. How does a model take in that both people and words differ?

**Why it matters.** Not all groups sit inside each other. If the same words, plates or sentences return for everybody,
two kinds of groups lie across each other. Leaving one out hides a part of the scatter, or lets it pass for an effect.

**The goal.** Tell crossed from nested groups, and fit models for both full and partial crossings.

## What you will learn

- How to recognize crossed groups.
- What a Latin square is good for.
- How to make a model smaller when it asks for too much.

## Data

Reaction times to coloured words, the wear of four materials, the effect of penicillin on 24 plates, and the pitch of
voices. The penicillin data comes with the R package lme4. The lessons follow the course
[Mixed effects models](https://cambiotraining.github.io/stats-mixed-effects-models/) of the University of Cambridge,
chapter by chapter, and compare the numbers it prints with ours.

## Step: Nested or crossed?

In the Stroop task people name the colour a word is printed in. "Red" printed in green is harder than "red" in red.

Each of the 36 words was seen by all 12 people. Word 4 is the same word for everybody, so words are not nested in
people: the two are **crossed**. If a design is best drawn as a grid and not as a tree, its groups are crossed.

## Step: How are crossed groups written?

In the same way as nested ones: `(1 | item) + (1 + congruency | subject)`. The program sees from the data which word
goes with which person. That is why names must not repeat by accident, as lesson 6 showed.

The effect of the wrong colour may differ from person to person, so it has a slope there. A word is either congruent or
not, so words cannot have one.

A wrong colour costs 58 ms. Words differ little (6 ms), people more (12 ms), and the wrong colour costs some people more
than others (13 ms).

## Step: What if not every pair was measured?

A machine tests how fast four materials wear, four samples at a time. Runs differ, and so do the positions in the
machine. All combinations would take 64 measurements. The **Latin square** takes 16: each material occurs once in each
run and once in each position.

The model needs nothing special. It takes out the runs and the positions, and the error of a difference falls from 10.8
to 5.5. With four runs and four positions, the two variances themselves are only rough.

## Step: What if there is no question but the scatter?

Six samples of penicillin were tested on 24 plates. Nobody asks whether sample A is better than B. The question is how
much of the scatter comes from the plates and how much from the samples. So everything is random, and only the average
is fixed.

Samples differ by 1.93 mm and plates by 0.85 mm. The lines in the picture have all the same shape, because a plate
raises or lowers all samples alike.

## Step: Do people speak higher when they are polite?

Six people said seven sentences, once politely and once informally. People and sentences are crossed. The gender varies
between people only, the context within both.

The largest model possible has 6 variances, and its fit is singular. The one with heights only is not worse (p = 0.97),
so it is the better choice.

Now read the sign. The coefficient of the polite context is **-27.4**: women speak lower, not higher, when they are
polite, and men as well, by 11.8 Hz. The averages in the picture show it. The course's closing text says "higher", which
its own table contradicts. The study the data comes from, on formal and informal Korean, reported lower voices, too
(Winter and Grawunder, 2012).

Whether men and women differ in this is open: the interaction has p = 0.16.

## Step: Why do some digits differ from the course?

The largest voice model is singular, and lme4 stops a little before its best fit. The variances differ by less than 0.1
percent.

## Step: Are these the numbers of the course?

The table compares the remaining numbers with ours.

The Python program leaves out the two models with random slopes. statsmodels has no direct way to cross groups, and
needs a trick for it: all rows form one group, with a part for each column.

## Exercises

1. By how much do the 24 plates differ, compared with the 6 samples? Give the two standard deviations.
2. Take the interaction out of the pitch model. By how many hertz do people change their voice when they are polite?
3. How much time does a wrong colour cost the person who is hindered most, and the one who is hindered least?

## Common mistakes

- **Calling groups nested because there are two of them.** Ask whether word 4 is the same word for everyone.
- **Forgetting the words.** An effect found with ten words may belong to these ten words.
- **Reading the size of a coefficient but not its sign.** Compare it with the averages.
