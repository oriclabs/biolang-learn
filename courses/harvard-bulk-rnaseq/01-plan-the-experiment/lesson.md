# Plan an RNA-seq experiment before you touch a tube

**The question.** You can pay for a fixed number of reads, and you can prepare two samples at a time. How many replicates do you take, and which samples go together?

**Why it matters.** No program can repair a bad plan. If all samples of one treatment were prepared on Monday and all of another on Tuesday, nobody can say whether a gene
changed because of the treatment or because of the day.

**The goal.** Follow the planning lesson of Harvard's bulk RNA-seq course: choose replicates over reads, find a confounded plan, and do the course's exercise with 12
samples in six batches.

## What you will learn

- Why more replicates usually help more than more reads.
- What confounding is, and how to let the computer find it.
- How to spread treatments over batches and people.

## Data

| File | What it holds |
|---|---|
| `exp_design_table.xlsx` | The course's plan: 12 samples, their treatment, sex and replicate. The batch column is empty; you fill it in |

## Step: Read the plan.

Three treatments, A, B and C, with four replicates each. Two of the four are female and two are male.

These are **biological replicates**: different animals. Measuring the same animal four times would tell you about the machine, not about the treatment.

## Step: See what reads and replicates buy.

Take one gene that rises 1.5 times. How likely is it that you notice? That depends on two kinds of noise. Few reads give shaky counts, and more reads cure that. Animals
also differ from each other, and only more animals cure that.

![Chance to notice a gene by reads and replicates](figures/chances.svg)

Compare plans that cost the same 120 million reads per treatment: 3 replicates with 40 million reads each find the gene 29% of the time, 6 with 20 million 44%, and 12 with
10 million 60%. The curves also flatten: after about 20 million reads, more of them hardly help.

The numbers come from a simple formula for one gene, with a usual amount of difference between animals (a dispersion of 0.1) and no correction for testing many genes. Use
them to compare plans, not as a promise. The course's advice for real projects is 15 million reads or more per sample with more than three replicates, and at least 30 million if you care about
rare genes or about the different transcripts of a gene.

## Step: Fill the batches in the order of the list.

RNA can be taken from two samples at a time, so 12 samples need six batches. The easy way is to go down the list. Look at the result: every batch holds one treatment
only.

## Step: Ask whether the treatments can still be told apart.

Write the plan as a table of zeros and ones, with a column for each treatment and batch beyond the first. If some columns can be made from others, the plan is **confounded**. Here there are 8 columns,
but only 6 are independent. The effect of the treatment and the effect of the batch are mixed, and no analysis can separate them.

`svd` finds how many columns are independent: it counts the numbers in `d` that are not zero. The computer's zero may be a tiny number, so we count those above 0.000001.

## Step: Mix the treatments in every batch.

Now each batch holds two different treatments, and each pair, A with B, A with C and B with C, appears twice. All 8 columns are independent, so the treatments can be
compared.

Both samples of a batch have the same sex. So the difference between the sexes can't be told from the batch, but it also can't disturb the comparison of the
treatments.

## Step: Compare with batches of three.

Small batches have a price. With two samples per batch, the error of B against A is 0.82 times the noise of one sample. If you could prepare three at a time, one of each
treatment, it would be 0.71. The first plan has no error to report, because it has no answer.

## Step: Share the work between two people.

This is the course's bonus question. Two people, AB and CD, take three batches each. Each of them prepares two samples of every treatment, so a difference between their hands
can't look like a treatment.

Keep the batch and the person in the table that travels with your data. The analysis can only allow for what was written down.

## Before the samples reach you

The course opens with how RNA becomes reads. In short:

1. Take out the RNA, and remove leftover DNA.
2. Keep messenger RNA by its poly(A) tail, or remove ribosomal RNA, which is most of what a cell holds.
3. Break it into pieces and copy them into DNA. A stranded kit remembers which strand each came from.
4. Add adapters, and make more copies.
5. Read one end of each piece, or both ends. One end is enough to count genes. Both help to tell transcripts apart.

Samples with different index sequences can share a lane. Put all samples in every lane, and the lane can't become a batch.

The course runs on Harvard's cluster, and its pages on logging in and submitting jobs are for that machine. The next lessons run the same tools on your own computer.

## Common mistakes

- **Pooling animals to save money.** A pool counts as one replicate, however many animals are in it.
- **Preparing the controls first.** That makes the day a batch, and confounds it with the treatment.
- **Hoping that software removes the batch.** It can, but only if the batch is not confounded.

## Your own data

Replace the Excel file with your own list of samples. Keep the column names `sample`, `treatment`, `sex` and `replicate`, or change them in the first step. Then fill in `batch_of` and see what
`judge` says.

## Exercises

1. Two of your samples fail: sample5 and sample7. Can the treatments still be compared in the mixed plan?
2. All of treatment A is female, B is male and C has both. Is treatment confounded with sex?
3. How many replicates with 20 million reads do you need for an 80% chance to notice the gene?
