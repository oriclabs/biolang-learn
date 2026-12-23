# Which peaks change?

**The question.** Without PRDM16, where in the genome does the histone mark H3K27ac become
stronger, and where weaker?

**Why it matters.** PRDM16 is a protein that switches enhancers on and off while the cortex grows.
An enhancer that is active carries H3K27ac, so the places where the mark changes point to the
enhancers PRDM16 acts on.

**The goal.** Compare three normal samples (WT) with three without PRDM16 (cKO) at 85,868 sites,
decide with two statistical tests which sites changed, and draw the result.

## What you will learn

- Why the comparison uses reads counted in every sample, and not the lists of peaks.
- How to check the samples with a PCA and a correlation heatmap before testing.
- Why two good tests, edgeR and DESeq2, give different numbers of sites.
- How to read an MA plot and a volcano plot.

## Data

The same study as before: H3K27ac in the cortex of mouse embryos.

| File | What it holds |
|---|---|
| `dbObj.rds` | the course's DiffBind object: the sites, and for each sample the reads counted at every site in the ChIP and in its control |

Counting needs the alignments of all samples, many gigabytes, and hours of computing. The course
ran it once and gives the result as an R file. `read_rds` reads that file without R.

DiffBind had first made one list of sites for all samples: those with a peak in at least two of the
six. Most of the sites are 401 bases wide, centred on the strongest point.

## Step: Read the counts.

| Sample | Reads | In the sites | Reads in the sites |
|---|---|---|---|
| WT_REP1 | 14,916,464 | 20% | 2,983,293 |
| WT_REP2 | 21,174,308 | 18% | 3,811,375 |
| WT_REP3 | 14,433,557 | 20% | 2,886,711 |
| cKO_REP1 | 13,292,841 | 22% | 2,924,425 |
| cKO_REP2 | 13,900,397 | 20% | 2,780,079 |
| cKO_REP3 | 16,677,061 | 20% | 3,335,412 |

The share of reads in the sites is called **FRiP**, the fraction of reads in peaks. It is about
the same in all samples, so none of them is much noisier than the others.

Two corrections come before any comparison:

1. **The control is taken off.** The reads of the control, DNA that was not enriched, are
   subtracted at each site. A result below 0 becomes 0. (The course's text says at least 1; the
   DiffBind it links to and the one used here take 0.)
2. **The depth is evened out.** WT_REP2 has 1.6 times as many reads as cKO_REP1, so its counts are
   higher everywhere. Each sample is divided by its number of reads over the average.

## Step: Compare the samples in two dimensions.

A **PCA** finds the directions in which the samples differ most. Here each sample is a point, from
the log2 of its counts at all sites.

The first direction holds 32% of the variation and separates WT from cKO: the largest difference in
the data is the one the study is about. The second, 22%, separates samples of the same group: WT_REP3
and cKO_REP2 lie apart from their partners.

## Step: Draw how alike the samples are.

Each cell is the correlation of two samples over all sites, and the trees join the samples that are
most alike. The six fall into two groups, WT and cKO. All correlations are above 0.8, because most
sites do not change.

## Step: Test every site for a change.

A site where the averages differ has not necessarily changed: samples of the same group differ too.
A test compares the difference between the groups with the difference within them. Both methods here
were made for RNA-seq counts:

- **DESeq2** (`nb_fit`, `nb_test`) estimates how much each site varies, drawing the estimate towards
  that of sites with similar counts, and asks how many standard errors the change is from 0.
- **edgeR** (`nb_ql_test`) uses one value of the variation for all sites and a second one for each,
  and compares the two groups with an F test.

With 85,868 tests, thousands would have a p-value below 0.05 by chance alone. The **FDR**, false
discovery rate, corrects for this: of the sites with an FDR up to 0.05, about 5% are expected to be
false.

`nb_shrink` then gives a careful estimate of the change, the **fold**, on the log2 scale: 1 means twice
as strong in cKO, −1 half as strong. Where the counts say little, the estimate is drawn towards 0.

## Step: Compare the two tests.

| FDR up to | edgeR | DESeq2 | Both |
|---|---|---|---|
| 0.01 | 1,197 | 458 | 457 |
| 0.05 | 2,613 | 934 | 934 |
| 0.1 | 4,042 | 1,411 | 1,411 |

At 0.05, every site DESeq2 finds is also found by edgeR, which finds nearly three times as many.
Neither number is the truth. The tests differ in how they treat the variation within a group,
which three samples show only roughly. The sites both find are the safer choice, and the steps below
use DESeq2's.

The course's page shows 2,467 and 926 sites, from older versions of the two packages. The versions
here find 2,625 and 925 with the same code.

## Step: Draw the samples again, by the changed sites only.

Now the first direction holds 88% of the variation. This is no new evidence: the sites were chosen
because they separate the groups. The figure shows how clearly they do, and that WT_REP3 still
stands apart from the other two WT samples.

## Step: Draw the change against the strength.

This is an **MA plot**. To the right are strong sites, at the top those stronger in cKO. Blue is
the crowd of all sites, darkest where most of them are; magenta are the 934 changed sites.

The crowd should lie on the line at 0, since most sites do not change. It does, and the red curve,
a smooth average, stays close to the line, so evening out the depth was enough. Among strong sites
a small change is found; among weak ones only a large change is.

## Step: Draw the change against the evidence.

A **volcano plot**: the change from left to right, and the evidence upwards as −log10 of the FDR, so
that 5 means an FDR of 0.00001. Sites that changed most surely are at the top. The highest is on
chromosome 3, over six times as strong in cKO, a log2 change of 2.67.

More of the sites are stronger without PRDM16 (600) than weaker (334).

## Step: Draw the most variable sites as a heatmap.

Each row is a site, green where a sample is above the average of that site and red where it is below.
The bars at the top give the group and the replicate.

**These are not the changed sites**, although the course says so. Called this way, DiffBind draws the
1,000 sites that vary most over all samples; 246 of them are among the 934. This is why there are
rows in which only one sample differs from the rest, such as WT_REP3. In R,
`dba.plotHeatmap(dbObj, contrast = 1, correlations = FALSE)` draws the changed ones.

## Step: Save the results.

One table with every site and its change, and two BED files with the places that are stronger in cKO and in
WT. The next lessons ask what these places are. In the table, `conc` is the average strength over the six
samples on the log2 scale, and `conc_cko` and `conc_wt` that of each group.

## Common mistakes

- **Comparing lists of peaks.** A peak called in one group and not in the other may have missed the
  limit by a little. Count reads at the same sites in all samples, and test the counts.
- **No replicates.** With one sample in each group there is no way to know how much samples of the
  same group differ. DiffBind asks for at least two, and three are better.
- **Reading Conc_cKO − Conc_WT as the fold.** The fold column is drawn towards 0. For the site at the top of
  the table the plain difference is 2.79 and the fold is 2.67; for weak sites the two can be far apart.
- **BED files that start one base late.** BED counts from 0 and DiffBind's table from 1, so a start must be
  made one smaller. The course writes it as it is, which moves the start by one base.
- **Assuming that most sites stay the same when they do not.** If a treatment lowers a mark everywhere, evening
  out the depth hides it. Such an experiment needs a spike-in, DNA of another species added
  in a known amount.

## Your own data

1. Call peaks in each sample, and make one list of sites from those found in at least two.
2. Count the reads of every sample and its control at these sites, with DiffBind or another counter.
3. Make a table with a row for each site and a column for each sample, and take the control off.
4. Name the groups in the design, and the group to compare with as its `reference`.
5. Look at the PCA before the results. If the samples do not separate by group, find out why first.

## Exercises

1. How many sites does DESeq2 find at an FDR of 0.01, and how many at 0.1?
2. On which chromosome are most of the sites found at 0.05, and how many are there?
