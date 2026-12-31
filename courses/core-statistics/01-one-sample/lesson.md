# Is the average what we think it is?

**The question.** Someone says that male guppies of the Guanapo River are 20 mm long on average. You
measured 29 of them. Do your fish agree?

**Why it matters.** Many questions have this form: does a machine fill the promised amount, does a drug
dissolve in the time on the label? You have one group of measurements and one claimed value.

**The goal.** Choose between two tests, check that the data allow them, and write the answer in one
sentence. Then do it again for a drug.

## What you will learn

- The five tasks that come with every test: state the question, look at the data, check what the test
  assumes, run it, report it.
- Three ways to judge whether data look normal, and why none of them settles it alone.
- What a p-value says, and what it does not.
- When to use the Wilcoxon signed rank test in place of a t-test.

## Data

Two small files of the course: the lengths of 29 guppies in millimetres, and the times in seconds that
eight samples of a drug took to dissolve in gastric juice.

## Step: Read and summarise the fish.

Always look before you test. The mean is 18.3 mm and the median 18.8 mm. They are close to each other,
which hints at a symmetric shape, and both are below 20. The box plot shows no value that looks like
a typing error, and one short fish of 11.2 mm.

Is 18.3 far from 20? That depends on how much the fish vary (the standard deviation is 2.6 mm) and on
how many there are. Weighing the two is what the test does.

## Step: Are the data normal enough?

A t-test assumes that the values come from a normal, bell-shaped distribution, and that each fish says
nothing about the next one. The second point cannot be seen in the numbers. It depends on
how the fish were caught. For the first there are three looks, from weak to strong:

1. **A histogram.** One hump, roughly symmetric. Many other shapes look like that too.
2. **A Q-Q plot.** Each value is drawn against the one that a normal curve would give at that rank. Normal
   data lie on the line. Here the ends leave it a little.
3. **The Shapiro-Wilk test.** It asks how likely such data are if the source is normal: p = 0.176. That is no
   reason to doubt it.

No single look decides. With few values the test sees nothing wrong with almost any data, and with
thousands it objects to small bends that do no harm. Taken together: normal enough, with some doubt about
the ends.

## Step: What do other shapes look like?

A Q-Q plot takes some practice, so here are four sources, 200 made-up values each.

- **Normal.** The dots follow the line. Even here the ends wander, by chance alone.
- **Uniform.** The values stop on both sides, and the dots make an S that is flat at the ends.
- **t.** More extreme values than a normal curve has, so the ends turn away from the line the other way.
- **Exponential.** A long tail to the right, and the dots bend up on one side.

The Shapiro-Wilk test accepts the first and rejects the other three.

## Step: Is the mean 20 mm?

The test measures the distance between 18.3 and 20 in units of the standard error, 0.48 mm. That gives
*t* = -3.55. If the true mean were 20 mm, a distance this large in either direction would come up in only
0.14% of such samples. That share is the **p-value**, 0.0014.

It is common to call a result significant below 0.05. The limit is a habit and not a law. A small p-value
speaks against the claim; a large one does not prove the claim. How to report it:

> A one-sample t-test showed that the mean length of male guppies (18.3 mm) differs from 20 mm (p = 0.0014).

The interval says more than the p-value: with 95% confidence the mean lies between 17.3 and 19.3 mm.

## Step: What if the data are not normal?

The **Wilcoxon signed rank test** does not need a normal shape. It ranks the distances from 20 mm and asks
whether the longer and the shorter fish share the ranks evenly. It needs data that are roughly symmetric
around the median, which the two plots allow. The result is p = 0.0012, for the median of 18.8 mm: the same
answer as before.

A test on ranks uses less of the data, so if both are allowed, the t-test finds a real difference more
often.

## Step: Does the drug need 45 seconds?

This is the course's exercise. Try it before you read on: eight times, a claim of 45 seconds, five tasks.

The mean is 45.2 s and the median 45.35 s. Nothing speaks against a normal shape (p = 0.96), though eight
values cannot say much. The t-test gives p = 0.72 and the Wilcoxon test p = 0.64. So these data give no
reason to doubt the 45 seconds. That is not the same as proof: a difference of half a second could hide
behind eight values.

## Step: Are these the numbers of the course?

The course publishes what its R and Python code printed. Each of our numbers is compared with the printed
one, and agrees if it rounds to it. All twelve do.

## Common mistakes

- **Testing first and looking later.** A typing error of 191 mm in place of 19.1 would change the answer, and only a
  plot shows it.
- **Reading a large p-value as "the same".** It means that these data cannot tell the difference.
- **Measuring one fish several times and counting each as a fish.** The values are then not independent, and the
  p-value is too small.
