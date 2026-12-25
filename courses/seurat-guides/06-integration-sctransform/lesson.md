# Two samples, each with its own model

**The question.** Can two samples be brought together when each was normalized by a model of its own?

**Why it matters.** Samples are read to different depths and differ in quality. One model for all of them would mix these differences with biology. A model for each sample removes them where they arise.

**The goal.** You repeat the last lesson with SCTransform in place of log-normalization, and learn the one extra step that tests between samples then need.

## What you will learn

- How SCTransform works with several samples.
- How to integrate samples normalized this way.
- Why counts must be brought to one depth before genes are tested.

## Data

The blood cells of the last two lessons: 6,548 untreated (`CTRL`) and 7,451 treated with interferon beta (`STIM`), from Kang and others (2018).

## Step: Normalize each sample with a model of its own.

`sc.sctransform_samples` fits SCTransform to each sample. Then it chooses the genes that vary most in both. A gene needs a model in each sample to be used.

`CXCL10` is among the ten most variable genes. It is a gene that interferon switches on. The map shows what that leads to:

![Without integration](figures/apart.png)

Monocytes, T cells and B cells each fall into an untreated and a treated part. Normalization alone does not remove the effect of the treatment, and it should not.

## Step: Bring the samples together.

The anchors are now sought with SCTransform's residuals. The rest is as before:

![With integration](figures/together.png)

There are 19 groups, and every one holds cells of both conditions. In group 8, though, 585 of 634 cells are treated. It is worth asking what those cells are, and whether they are a state that interferon brings about.

The sizes of the groups are not quite Seurat's. The joined components agree to about seven digits, and the search for groups is sensitive to the next one: when Seurat's own components are changed by one part in ten million, its groups change in four tries of five. Such a change moves cells at the edges of groups. BioLang finds 19 groups, as Seurat does.

## Step: Bring the counts to one depth and test.

SCTransform also gives corrected counts: what each cell would show, had all cells of its sample been read to the same depth. But that depth differs between the samples. Compared as they are, every gene would look a little higher in the deeper sample.

`sc.comparable_samples` works the counts out again, for the depth of the shallower sample. Only then are treated and untreated B cells compared.

The list has the same 15 genes as in the last lesson, led by `ISG15`, `IFIT3` and `IFI6`. The order changes a little further down. A strong answer does not hang on the way of normalizing.

## Common mistakes

- **Testing without one common depth.** Seurat refuses to. By hand it is easily forgotten.
- **Testing on residuals.** Use the corrected counts. Residuals are for components, groups and maps.
- **One model for samples of very different quality.** Fit each sample by itself.

## Exercises

1. In how many of the 19 groups do at least two thirds of the cells come from one condition?
2. How many of the ten most variable genes are also among the ten of the last lesson, with log-normalization?
3. How many genes have an adjusted p-value below 0.05 between treated and untreated naive CD4 T cells?
