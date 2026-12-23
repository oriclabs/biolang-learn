# Where are the peaks?

**The question.** Each sample has about 100,000 places where the histone mark H3K27ac is
strong. Which genes are they near, and do they lie at the starts of genes, inside genes, or far
from any?

**Why it matters.** H3K27ac marks active promoters and active enhancers. A promoter is at the
start of its gene; an enhancer can be far away, in an intron or between genes. Where the peaks
lie says which of the two they may be, and whether the experiment looks as it should.

**The goal.** Give every peak its nearest gene and the kind of place it lies in, compare the six
samples, and draw how the peaks lie around the starts of all genes.

## What you will learn

- How a peak gets its nearest gene and one feature, though it may overlap several.
- What share of H3K27ac peaks is in promoters, introns and between genes.
- How to read an average profile and a heatmap around the starts of genes.

## Data

The same study as before: H3K27ac in the cortex of mouse embryos, three normal samples (WT) and
three without PRDM16 (cKO). Two databases say where the genes are and what they are called.

| File | What it holds |
|---|---|
| `<sample>_peaks.narrowPeak` | the peaks MACS2 called in each sample: chromosome, start, end, name and six more columns |
| `TxDb.Mmusculus.UCSC.mm10.knownGene_3.10.0.tar.gz` | transcripts, exons and coding parts of UCSC's known genes, for mouse genome mm10 |
| `org.Mm.eg.db_3.22.0.tar.gz` | the symbol of each gene ID |

The last two are Bioconductor packages. Each holds a SQLite file, which any language can read.
Unpacked, they take 460 MB.

## Step: Read the peaks and the genes.

The database lists 142,446 transcripts with their exons and coding parts; 102,339 belong to a
known gene. `transcript_parts` works out the rest: the introns, the untranslated ends (5' UTR
and 3' UTR), and the 300 bases after the end of each transcript.

The gene models must be of the genome the reads were aligned to, here mm10. With another version
every position would be wrong.

## Step: Name the nearest gene and the feature of each peak.

**The nearest gene.** A transcript starts at its **transcription start site**, TSS: its first
base on the + strand and its last on the - strand. Each peak gets the gene whose TSS is nearest,
and the distance to it: 0 when the peak covers the TSS, negative when the peak is before the gene.

**The feature.** A peak can overlap an exon of one transcript and an intron of another, so the
kinds of place are ranked, and the first that fits is kept:

1. Promoter: at most 3 kb from the nearest TSS
2. 5' UTR
3. 3' UTR
4. Exon, the first or another
5. Intron, the first or another
6. Downstream: within 300 bases past the end of a gene
7. Distal Intergenic: none of these

These are ChIPseeker's rules and the course's settings. In WT1, 100,559 of the 100,570 peaks are
annotated. The other 11 are on small pieces of the genome that have no known gene.

The nearest gene is a guess at which gene a peak acts on. For a peak in a promoter it is usually
a good one; an enhancer can skip the nearest gene and act on one further away.

## Step: Count the features.

| Feature | WT1 peaks |
|---|---|
| Promoter, within 1 kb | 20.82% |
| Promoter, 1 to 2 kb | 3.85% |
| Promoter, 2 to 3 kb | 3.17% |
| 5' UTR | 0.21% |
| 3' UTR | 1.83% |
| First exon | 1.60% |
| Other exons | 2.97% |
| First intron | 11.97% |
| Other introns | 25.65% |
| Downstream | 0.15% |
| Distal intergenic | 27.77% |

More than a quarter of the peaks are in promoters, although promoters are a small part of the
genome. Most of the others are in introns or between genes, where many enhancers are. This is
what is expected of H3K27ac.

## Step: Draw the features as a pie.

The table above as a circle. It shows the large shares; the small ones have to be read from the
legend.

## Step: Draw them as a bar.

The same shares, end to end. A bar is easier to compare with another bar than a pie with
another pie, so this is the form used below for six samples.

## Step: Draw which features a peak has at once.

The ranking keeps one feature for each peak. This UpSet plot shows all of them: a column for
each combination, the dots below saying which. `genic` means over an exon or an intron.

The largest groups are 37,783 peaks over introns only and 28,042 far from any gene. The third,
12,185 peaks, is over a promoter, a 5' UTR, an exon and an intron all at once: these peaks cover
the start of a gene.

## Step: Draw how far the peaks are from the start of a gene.

Each colour is a range of distances. Peaks before the nearest TSS are drawn to the left and
those after it to the right; a peak that covers the TSS counts half on each side. About a
fifth lie within 1 kb, and more than half are over 10 kb away.

## Step: Compare the six samples.

The same two figures with a bar for each sample. The samples look much alike, as they should:
it is the same mark in the same tissue. The course points to a small shift, with fewer peaks near
a TSS in WT than in cKO. Look at the replicates before believing it: within 1 kb there are 20.8,
19.5 and 25.3% of the WT peaks and 22.8, 23.4 and 23.0% of the cKO peaks. WT3, which has the
fewest peaks, is above all three cKO samples. The next lessons test for differences properly.

## Step: Count the peaks around the start of every gene.

For each gene, take the 4,001 bases from 2 kb before its TSS to 2 kb after it. Genes with the same
window share one, which leaves 24,514. Then ask at each base how many windows have a peak
there. Windows of genes on the - strand are read backwards, so that upstream is always on the
left.

This counts peaks, not reads: a strong peak and a weak one of the same width count alike.

## Step: Draw the average profile.

The count at each base, divided by the total, so that the curve sums to 1. The grey band shows
how much the curve would move with other genes: the windows are drawn again 1,000 times, with
replacement, and the band holds the middle 95% of the curves. It is so narrow here that it hardly
shows.

The peaks gather at the TSS, and more after it than before, with a small dip just before the
start. That dip fits what is known of active promoters: the DNA just before the start is kept
free of nucleosomes, so there is no histone to carry the mark.

**The course's curve looks different**, nearly the same on both sides. ChIPseeker means to turn the
windows of - strand genes round, but turns the wrong ones. The Comparison below has the details.

## Step: Draw every promoter as a row.

The profile is an average; the heatmap shows what it is made of. Each of the 14,731 windows with
a peak is a row, red where a peak covers it and blue where none does, the most covered at the top.
At the top peaks cover nearly the whole 4 kb, and further down they shrink to a narrow band just
after the TSS. A row of the picture is the mean of about 18 windows, which gives the colours in
between.

ChIPseeker's `tagHeatmap` draws every base of every window as a tile of its own. It ran out of
memory at 6 GB with one sample, which is why the course does not run it in class. Averaging first
needs little memory.

## Step: Compare the profiles of the six samples.

All curves in one figure, then each in a panel of its own with its band, then the six heatmaps
side by side. The shapes are the same. The tallest curve is WT3's: it has the
fewest peaks and on average the shortest, so more of its cover lies close to the TSS. The curve shows how
the peaks are spread, not how strong the mark is.

## Step: Save the results.

Five tables: every WT1 peak with its feature, distance and gene; the features and the distances in
all samples; the combinations; and the profiles.

## Common mistakes

- **Gene models of another genome version.** Peaks from mm10 need genes from mm10. The program
  does not notice, and every distance is wrong.
- **Taking the nearest gene for the target.** It is only the nearest. Finding the gene an enhancer
  acts on needs other data, such as expression or chromatin contacts.
- **Forgetting the strand.** The TSS of a gene on the - strand is its end coordinate. A profile that
  mixes the two directions looks symmetric, and hides what differs before and after the start.
- **Reading the profile as signal.** It counts peaks. For the strength of the mark, use the
  read coverage in the bigWig or BAM files.

## Your own data

1. Read your peaks and name the columns `chrom`, `start` and `end`.
2. Get the gene models of your genome: a TxDb package, or a GTF file read with `read_gtf`, which
   `transcript_parts` takes as it is.
3. Check that both write chromosomes the same way, `chr1` or `1`.
4. Choose how far a promoter reaches. The course uses 3 kb; 1 kb is stricter.

## Exercises

1. How many peaks of cKO2 have their nearest start of a gene more than 100 kb away?
2. For how many peaks of WT1 is *Prdm16* the nearest gene, and how many of them are within 3 kb
   of its start?
