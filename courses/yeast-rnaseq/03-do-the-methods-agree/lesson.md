# Do the methods agree?

**The question.** DESeq2, edgeR and limma are all used for such experiments. Does it matter which one you take?

**Why it matters.** If a finding depends on the program, it is not much of a finding. Comparing methods shows which
genes are safe and which are a matter of taste.

**The goal.** Test the same counts with three methods, and compare the lists.

## What you will learn

- How models for counts differ from voom's.
- What the correction for many tests does.
- How to compare lists of genes.

## Data

Reads of baker's yeast (Lee and others, 2008), counted for 7,127 genes: three samples of the wild type and three of a
mutant that cannot break down RNA as it should. The lessons follow the chapter on differential expression of the
[RNA-seq data analysis workshop](https://genomicsaotearoa.github.io/RNA-seq-workshop/) by Genomics Aotearoa and the
University of Otago, and compare the numbers it prints with ours.

## Step: What does DESeq2's model say?

DESeq2 takes the counts as they are. It describes them with the **negative binomial** distribution, which allows
more scatter than pure chance. How much more is estimated for each gene, with help from genes of a similar size.

297 genes have no reads and get no result. Of the other 6,830, about 37 percent are higher in the wild type and as many
lower.

## Step: How strict is the adjustment?

If no gene differed at all, about 340 of the 6,830 would still have p below 0.05. The method of **Benjamini and Hochberg** keeps the share of
false findings among the found at 5 percent. It gives 4,811 genes.

**Holm**'s method makes sure that there is probably no false one at all. At 0.01 it leaves about 3,430.

## Step: What does edgeR's model say?

edgeR also uses the negative binomial distribution, and adds a second number for each gene that says how uncertain its
scatter is.

The workshop uses edgeR's older **exact test**, which finds 5,242 genes. BioLang does not have it. We use the method that
edgeR's authors recommend today, which finds 5,305 in BioLang and 5,293 in R.

These two differ because edgeR uses an approximation where the scatter is very small, as in this experiment. For
genes with tens of thousands of reads it is some way off. BioLang calculates the formula itself.

## Step: Do two of them agree?

All 4,811 genes of DESeq2 are also found by edgeR, which finds 494 more. Here edgeR is the less strict of the two.

## Step: Do all three?

4,764 genes are found by all three. DESeq2 has none of its own, edgeR has 210 and limma 92.

The last picture compares the fold changes of DESeq2 and limma. For genes with more than ten reads the typical difference is
below 0.02. For genes with fewer it is about 0.25.

The workshop takes limma's genes at 0.01 and the others' at 0.05, which makes limma look stricter than it is. We take 0.05
for all.

## Step: Why do some digits differ from the workshop?

BioLang's search for the scatter of each gene ends at a slightly different point than DESeq2's. The numbers differ by up
to 0.1 percent, and with Holm's method two genes more are found. For the very smallest p-values, such as 1e-212, the same
small step makes a larger difference, which changes nothing about the result.

PyDESeq2 differs more: 4,900 genes in place of 4,811. It estimates the same scatter for each gene as DESeq2. But the curve
it draws through all genes lies about a quarter lower, so the genes seem less variable and more of them pass.

## Step: Are these the numbers of the workshop?

The table compares the remaining numbers. The Python program uses PyDESeq2, and has nothing for edgeR and limma.

## Exercises

1. The workshop takes limma's genes at 0.01, and the others' at 0.05. How many genes do DESeq2 and limma share then?
2. And with 0.05 for both?
3. Take one sample away from each group. How many genes does DESeq2's model still find?

## Common mistakes

- **Trying three methods and reporting the longest list.** Choose the method before you see the results.
- **Comparing lists with different limits.** Use the same one for all.
- **Taking the genes in all three as proof.** The methods share the same six samples, and their mistakes.
