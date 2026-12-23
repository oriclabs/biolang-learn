# Which of 10,000 small p-values can you believe?

**The question.** You test 10,000 genes and 900 of them have a p-value below 0.05. How many of these are real?

**Why it matters.** Every genomics experiment tests thousands of things at once. A p-value below 0.05 then means very little: chance alone gives hundreds. Published lists of genes stand or fall with this point.

**The goal.** Follow the chapter on multiple testing: simulate thousands of experiments where the truth is known, and compare three ways to choose a limit.

## What you will learn

- Why a small p-value is not enough when there are many tests.
- What the family-wise error rate and the false discovery rate are.
- How the corrections of Bonferroni, and of Benjamini and Hochberg, work.
- What a q-value is.

## Data

The weights of 225 female mice on the same food, in grams. We draw groups from them and add an effect ourselves, so we know which effects are real.

## Step: Test 10,000 diets that do nothing.

Draw 12 mice as controls and 12 as treated, and run a t-test. Do this 10,000 times. No diet has any effect.

Yet 409 tests have a p-value below 0.05. That is about one in twenty, just as the definition of the p-value says. Every one of them is a mistake, a **false positive**.

## Step: Let one diet in ten work.

Now 1,000 of the 10,000 diets add 3 grams. We call every test with a p-value below 0.05 significant:

| | Diet does nothing | Diet works |
|---|---|---|
| Called significant | 361 | 553 |
| Not called | 8,639 | 447 |

914 tests are significant, and 361 of them are wrong. Ten more runs give between 355 and 396 false positives.

## Step: Allow no mistake at all.

The strict view: the chance of even one false positive must stay below 5%. This chance is called the **family-wise error rate**. With 10,000 tests and a limit of 0.01, it is practically 1.

**Bonferroni's correction** divides 0.05 by the number of tests. The limit becomes 0.000005. It is safe, but here it finds none of the 1,000 diets that work. That is a high price.

Šidák's limit, 0.00000513, is nearly the same. It assumes that the tests are independent, while Bonferroni's does not.

## Step: Accept a share of mistakes.

Often you can live with some mistakes. You will check the best genes again anyway. Then the useful question is: which **share** of my list is wrong? The average of this share is the **false discovery rate**, or FDR.

For "p-value below 0.05" we repeat the whole experiment 200 times. The FDR is 0.45. Nearly half of the list is wrong.

The histogram of the p-values shows the same. Tests without an effect spread evenly from 0 to 1, up to the black line. The real effects pile up on the left, above the line. In the first bar about half lies below the line.

## Step: Choose the limit from the p-values.

**Benjamini and Hochberg's** method works like this:

1. Sort the p-values.
2. Compare the smallest with 0.05 × 1 / 10,000, the second with 0.05 × 2 / 10,000, and so on.
3. Find the last one that lies below its limit. Call it and all smaller ones significant.

In the plot this is the last point under the straight line. Here it calls 24 tests, with p-values up to 0.00012. Bonferroni finds 2 in the same data.

If you accept that half of the list is wrong, you get 1,002 tests.

## Step: Check that it keeps its promise.

Now 200 new experiments. The FDR is 0.034, below the promised 0.05. In 2% of the runs no test is called at all.

Why lower than 0.05? The method assumes that all tests could be null. Here only 90% are, and 90% of 0.05 is 0.045. The rest is chance: a new set of 200 runs would give a slightly different number.

## Step: Estimate how many tests are null.

Storey's idea: look at the large p-values. They come almost only from tests without an effect, so their number tells how many such tests there are. From the p-values above 0.1 we get 93%, and from a smooth curve through many limits 91%. The truth is 90%.

Multiply the FDR by this share and you get the **q-value**. It is a little less strict: 29 tests below 5% instead of 24.

A q-value belongs to one gene. If you take all genes up to this one, that share of your list is expected to be wrong.

## Common mistakes

- **Reporting genes by plain p-values.** Always give adjusted p-values or q-values.
- **Reading an FDR of 5% as "this gene is wrong with a chance of 5%".** It speaks about the whole list. The last genes of the list are less certain than the first.
- **Adjusting only the genes that already looked good.** All tests you did must count.
- **Using Bonferroni for a first search.** It is made for cases where one mistake is too many.

## Your own data

`p_adjust(p, "BH")` gives the adjusted p-values of a list, and `p_adjust(p, "bonferroni")` the strict ones. `q_values(p)` gives Storey's q-values. Draw the histogram first: it should be flat on the right. If not, something else is wrong, and the lesson on batch effects shows what.

## Exercises

1. You test 20,000 genes and none has an effect. How many p-values below 0.01 do you expect? What is Bonferroni's limit for 5%?
2. Five p-values: 0.001, 0.012, 0.039, 0.041 and 0.3. How many are significant at 5% with Bonferroni, and how many with Benjamini and Hochberg?
