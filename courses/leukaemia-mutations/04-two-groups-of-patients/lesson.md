# Two groups of patients

**The question.** Which genes are changed more often in one group of patients than in another?

**Why it matters.** When a leukaemia comes back after treatment, it is not the same any more. Mutations that are new then may be the reason why the medicine stopped working.

**The goal.** Compare patients at first and after a relapse, and then look for mutations that belong to one type of leukaemia.

## What you will learn

- How to compare two groups gene by gene.
- How to compare one type with all others.
- Why three patients can give a small p-value, and why that is not enough.

## Data

Two small files with mutations of patients with **acute promyelocytic leukaemia**: 124 at first and 58 after a relapse (Madan and others, 2016). The 193 patients of the
other lessons come back in the second half, with the type of their leukaemia. The lessons follow the [guide of maftools](https://bioconductor.org/packages/release/bioc/vignettes/maftools/inst/doc/maftools.html),
a widely used R package for the mutations of tumours, and compare the numbers it prints with ours.

## Step: How many patients are in each group?

The files were written with the line ends of old Mac computers. If a program tells you that such a file has a single line, this is why.

## Step: Which genes differ between the two groups?

*PML* is changed in 1 of 124 patients at first, but in 11 of 58 after a relapse. *RARA* goes from none to 7. These two genes are joined in this leukaemia, and the medicines
act on the joined protein. Changes in it can keep the medicine from working.

We test only genes that are changed in at least 5 patients of one group. A gene changed once can never give a clear answer.

## Step: Does a type of leukaemia have its own mutations?

Doctors sort this leukaemia into the types M0 to M7 by the look of the cells. For each gene and type we compare the patients of the type with **all others**. That makes 160 tests of 20 genes.

*IDH1* is found in 25 percent of type M1 and in 5 percent of the others. *TP53* is changed in all three patients of type M7. Both hold after adjusting. The other six do not.

Be careful with M7: the adjusted p-value is small, but it rests on three people.

## Step: Why do the odds ratios differ a little?

As in the second lesson, R ends its search for the ratio early. The difference is below 0.02 percent for the ratios, and up to 0.6 percent at the ends of their ranges.

## Step: Are these the numbers of the maftools guide?

## Exercises

1. How many of the 58 patients after a relapse have *PML* or *RARA* changed?
2. What would the p-value of *PML* be with half as many patients and half as many changes?
3. The files also hold a kind of variant named `ITD`, a piece of *FLT3* that is there twice. It is not in our list of kinds, nor in that of maftools, so it was left out. Does it differ between the groups?

## Common mistakes

- **Trusting a list of kinds blindly.** Print what the filter leaves out. Here it was 64 variants of an important gene.
- **Comparing percentages of small groups.** One patient more or less is 33 percent of three.
- **Forgetting that the groups are different people.** These are not the same patients before and after.
