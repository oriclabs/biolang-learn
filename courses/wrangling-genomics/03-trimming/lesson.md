# What is left of the reads after trimming?

**The question.** FastQC found low-quality bases at the ends of the reads and Nextera adapter
in all three clones. Before the reads are aligned: which bases and reads should go, and how
much of each file is left once they have?

**Why it matters.** A base the sequencer was unsure of looks like a mutation once it is
aligned, and a read that runs into the adapter does not align at all. Trimming removes both,
so the variants called in the next lessons are the clones' and not the machine's.

**The goal.** Run Trimmomatic's steps as the course does: on one pair of files first, then on
every pair in a loop. Then move the trimmed files to a folder of their own and check them with
FastQC again.

## What you will learn

- What Trimmomatic's steps do, and why their order matters.
- How a pair of files becomes four: reads kept with their mate, and reads whose mate was
  dropped.
- How to run the same trimming on every sample with a loop.

## Data

The reads of the three clones from the course's second lesson, and the adapter files that
come with Trimmomatic, from its repository at version 0.38, the version the course installs.

| File | What it holds |
|---|---|
| `SRR2584863_1.fastq.gz`, `SRR2584863_2.fastq.gz` | REL7179B, generation 15,000: 1,553,259 pairs of reads |
| `SRR2584866_1.fastq.gz`, `SRR2584866_2.fastq.gz` | REL11365, generation 50,000: 2,768,398 pairs |
| `SRR2589044_1.fastq.gz`, `SRR2589044_2.fastq.gz` | REL2181A, generation 5,000: 1,107,090 pairs |
| `NexteraPE-PE.fa` | The Nextera adapters, the ones FastQC found |
| `TruSeq2-PE.fa`, `TruSeq2-SE.fa`, `TruSeq3-PE.fa`, `TruSeq3-PE-2.fa`, `TruSeq3-SE.fa` | Trimmomatic's other adapter files |

## Trimmomatic's steps

Trimmomatic takes `PE` and two files of paired reads, or `SE` and one file, then the names of
the output files, then its steps, which run in the order given:

| Step | What it does |
|---|---|
| `ILLUMINACLIP` | Clips adapter sequence, from a file of adapters |
| `SLIDINGWINDOW` | Slides a window from the start of the read and cuts where the mean quality in it falls below a threshold |
| `LEADING` | Cuts bases off the start of a read while their quality is below a threshold |
| `TRAILING` | Cuts bases off the end of a read while their quality is below a threshold |
| `CROP` | Cuts the read to a given length |
| `HEADCROP` | Cuts a given number of bases from the start of the read |
| `MINLEN` | Drops a read shorter than a given length |
| `TOPHRED33`, `TOPHRED64` | Converts the quality scores to the Phred+33 or Phred+64 encoding |

BioLang's `trim_fastq()` takes the same steps, as Trimmomatic's text (`"SLIDINGWINDOW:4:20"`)
or as records (`{step: "sliding_window", window: 4, quality: 20}`). It keeps and cuts the same
reads at the same bases, so its output files hold the same records as Trimmomatic's.

For paired reads there are four outputs. `_1.trim` and `_2.trim` hold the pairs of which both
reads survived, in the same order. `_1un.trim` holds the first reads whose second read was
dropped, and `_2un.trim` the other way round.

## Step: Look at the Nextera adapters.

The course copies `NexteraPE-PE.fa` from Trimmomatic's installation into the folder of the
reads; this lesson's download puts it there with the other adapter files. It holds six sequences: `PrefixNX/1` and `PrefixNX/2` (19 bases each) and `Trans1`,
`Trans2` and their reverse complements (33 and 34 bases). Trimmomatic uses a pair of names
ending in `/1` and `/2` (`PrefixNX`) for its palindrome mode. That mode finds the
point where the two reads of a pair overlap and run into each other's adapters. It looks for
the other sequences anywhere in either read.

## Step: Trim one pair of files.

The course's steps for `SRR2589044`:

- `SLIDINGWINDOW:4:20` cuts each read where the mean quality of four bases first falls
  below 20.
- `MINLEN:25` then drops reads shorter than 25 bases.
- `ILLUMINACLIP:NexteraPE-PE.fa:2:40:15` clips the adapters. Its numbers allow 2 mismatches
  in a 16-base seed, and set the scores a palindrome match (40) and a simple match (15) must
  reach.

Of the 1,107,090 pairs, both reads were kept for 885,220 (79.96%), only the first for 216,472
(19.55%) and only the second for 2,850 (0.26%). 2,548 pairs (0.23%) were dropped. The
numbers are Trimmomatic's, the same as in the course.

## Step: Look at the output files.

The trimmed files are smaller than the reads they came from. `SRR2589044_1.trim.fastq.gz` is
95.7 MiB, against 123.2 MiB for `SRR2589044_1.fastq.gz`, and `SRR2589044_2un.trim.fastq.gz`
holds only 2,850 reads. Each program compresses in its own way, so the sizes are a little
different from the course's (94M and 91M for the two paired files); the reads in them are the
same.

## Step: Trim every pair with a loop.

The course loops over the files that end in `_1.fastq.gz`, takes the name of each sample from
the file name, and runs the same command. That trims `SRR2589044` again and writes over the
first run's files with the same reads.

| Sample | Pairs | Both kept | First only | Second only | Dropped |
|---|---|---|---|---|---|
| `SRR2584863` | 1,553,259 | 1,271,924 (81.89%) | 273,488 (17.61%) | 3,861 (0.25%) | 3,986 (0.26%) |
| `SRR2584866` | 2,768,398 | 2,053,874 (74.19%) | 578,725 (20.90%) | 131,060 (4.73%) | 4,739 (0.17%) |
| `SRR2589044` | 1,107,090 | 885,220 (79.96%) | 216,472 (19.55%) | 2,850 (0.26%) | 2,548 (0.23%) |

The second reads lose more than the first: their quality falls earlier. `SRR2584866`, whose
first reads were the worst of the three in FastQC's report, keeps both reads of the fewest
pairs.

## Step: Move the trimmed files.

The course moves every file with `.trim` in its name to `data/trimmed_fastq`: twelve files,
four for each sample.

## Step: Check the trimmed reads with FastQC.

This is the course's bonus exercise: FastQC run again, on all twelve trimmed files, its reports
written beside them.

Per base sequence quality now passes in every file. Before trimming it failed in three. The
lowest lower quartile at any position is 29 or more, where it was 2 at the ends of the worst
files. Adapter content passes everywhere too. The reads are no longer all 150 bases long, so
every file gets a warning for its length distribution.

The paired files hold reads as short as 6 to 17 bases. The course's order puts `MINLEN`
before `ILLUMINACLIP`, so a read cut short by the adapter clipping is not dropped. The
unpaired files' reads are all 25 bases or longer.

Of the 132 verdicts, 93 are PASS, 33 WARN and 6 FAIL:

- Per base sequence content fails in five files. Trimming does not change the uneven first
  bases.
- Per tile sequence quality fails for `SRR2584866_1un.trim`. A few tiles hold no reads that
  long at the last positions, and FastQC counts those tiles as 0 there.

## Step: Save the results.

Trimmomatic's counts for each sample, FastQC's basic statistics of each trimmed file, the
quality at each position of each trimmed file, and each module's verdict on each trimmed
file, one column a file.

## Common mistakes

- **Putting the steps in any order.** They run as given. Here `MINLEN` runs before the
  adapters are clipped, so some kept reads are shorter than 25 bases. Put `MINLEN` last to
  drop them.
- **Losing the pairing.** Aligners expect the two `.trim` files of a sample to hold the same
  pairs in the same order. Keep the unpaired reads apart, or align them as single reads.
- **Trimming with the wrong adapters.** These libraries were made with Nextera kits, as FastQC's
  adapter content showed; the TruSeq files would leave the Nextera adapters in the reads.

## Your own data

1. Look at FastQC's adapter content to see which adapters your reads hold, and pick the
   matching file.
2. Trim one sample first and read the counts: a large share dropped means the thresholds are
   too strict for your data.
3. Run the same steps on every sample, keep the outputs in their own folder, and run FastQC on
   them again.

## Exercises

1. What share of the pairs of `SRR2589044` was discarded?
2. Of what share were both reads kept?
3. What other adapter files came with Trimmomatic?
4. (Bonus) Is the quality at each position higher after trimming?

## Results

Trimmomatic and BioLang keep and cut the same reads at the same bases. All twelve trimmed files
hold the same records, and the counts of every sample are the same. FastQC and BioLang's
`fastq_qc()` agree on every trimmed file: every statistic, every position's quality and all
132 verdicts.
