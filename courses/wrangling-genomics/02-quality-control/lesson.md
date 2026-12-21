# How good are the reads of the three clones?

**The question.** Each of the three Ara-3 clones was sequenced as pairs of 150-base reads,
two files a clone. Before anything is done with them: how sure was the sequencer of each
base, where in the reads does that confidence fall, and does anything else look wrong?

**Why it matters.** Every later step trusts the bases it is given. Bad bases at the ends of
reads turn into false variants, and leftover adapter sequence stops reads from aligning. The
quality report decides what has to be trimmed in the next lesson.

**The goal.** Decode the quality line of one read by hand, then run FastQC on all six files
as the course does, read its reports, and list which of its tests each file fails.

## What you will learn

- How the fourth line of a FASTQ record encodes a quality score for each base, and what a
  score says about the chance of an error.
- What FastQC's per base sequence quality plot shows, and how to read the other modules.
- How to run one report on many files, and put their verdicts side by side.

## Data

The reads of the three clones, from the European Nucleotide Archive (the same runs as the
SRA's). The course uses the same six files.

| File | What it holds |
|---|---|
| `SRR2584863_1.fastq.gz`, `SRR2584863_2.fastq.gz` | REL7179B, generation 15,000: 1,553,259 pairs of reads |
| `SRR2584866_1.fastq.gz`, `SRR2584866_2.fastq.gz` | REL11365, generation 50,000: 2,768,398 pairs |
| `SRR2589044_1.fastq.gz`, `SRR2589044_2.fastq.gz` | REL2181A, generation 5,000: 1,107,090 pairs |

`_1` holds the first read of each pair and `_2` the second, in the same order.

## Step: Look at the first read.

A record is four lines: `@` and the read's name, the bases, `+`, and one quality symbol for
each base. The first read of `SRR2584863_1` is 150 bases long, and its quality line ends with
25 `#` symbols.

## Step: Decode its quality scores.

Each symbol is a number: its character code minus 33, the encoding of Sanger and of Illumina
1.8 onwards. `C` is 34 and `J` is 41, the highest; `#` is 2, the lowest these machines write.
A score Q means a chance of 10^(-Q/10) that the base is wrong: 1 in 100 at 20, 1 in 1,000 at
30. This read's scores run from 2 to 41, with a mean of 28.3. 34 of its bases score below 20,
and the last 25 all score 2: each of those is wrong more often than not.

## Step: Run FastQC on every file.

FastQC reads each file once and writes a report: an HTML page, a folder with its tables
(`fastqc_data.txt`), its verdicts (`summary.txt`) and its pictures, and a zip of that folder.
The course runs `fastqc *.fastq*` and moves the reports to `results/fastqc_untrimmed_reads`.
BioLang's `fastq_qc()` gives FastQC's numbers and verdicts, and `write_fastq_qc()` writes the
same folder. The references run FastQC 0.12.1 itself.

All six files hold reads of 150 bases, 50% GC, in the Sanger / Illumina 1.9 encoding.

## Step: Look at the quality at each position.

One box for each position, from position 10 on for groups of five: the box spans the middle
half of the reads' scores, the whiskers the 10th to the 90th percentile, the red line is the
median and the blue line the mean. The background is green above 28, orange from 20 to 28
and red below 20.

In every file the quality falls toward the end of the reads. The first reads of all three
clones keep a median of 31 or more at every position. The second reads of `SRR2584863` and
`SRR2589044`, and the first reads of `SRR2584866`, are the worst: their median falls to 27,
29 and 31, and their lower quartile reaches 2 by positions 135 to 144, so a quarter of the
reads end in bases that are almost certainly wrong there.

## Step: Decode the other FastQC outputs.

The other modules, for `SRR2584863_1`:

- **Per tile sequence quality:** the flow cell is divided into tiles; blue means a tile is no
  worse than the average at that position. Hot colours would show a bubble or a dirty patch.
- **Per sequence quality scores:** the most common mean quality of a read is 36, and 65% of
  the reads have a mean of 35 to 37.
- **Per base sequence content:** the share of each base at each position. The first bases are
  uneven, as in most libraries, so FastQC warns.
- **Per sequence GC content:** the reads' GC content against a normal curve of the same mean
  and spread; their shape differs enough for a warning.
- **Per base N content:** hardly any N: at most 0.025% of the reads, at the first position.
- **Sequence length distribution:** every read is 150 bases.
- **Sequence duplication levels:** if the file were cut down to one copy of each sequence,
  72.15% of the reads would be left. FastQC counts only the reads whose first 50 bases have
  been seen among the first 100,000 distinct sequences, and corrects for that.
- **Overrepresented sequences:** none.
- **Adapter content:** the share of reads that hold an adapter by each position. Nextera
  adapter rises toward the ends of the reads, to 9.4% of them by the last positions; the next
  lesson trims it.

The course also lists K-mer content. FastQC 0.12.1 leaves that module out unless it is
asked for, so none of the reports has it.

## Step: Read the summary of one file.

`summary.txt` holds one line a module: PASS, WARN or FAIL, the module, and the file.
`SRR2584863_1` passes eight modules and has warnings for three: per base sequence content,
per sequence GC content and adapter content.

## Step: Put the summaries together.

The course joins the six summaries into `docs/fastqc_summaries.txt` and finds the failures
with `grep FAIL`. Of the 66 verdicts, 40 are PASS, 14 WARN and 12 FAIL:

| Module | Files that fail it |
|---|---|
| Per base sequence quality | `SRR2584863_2`, `SRR2584866_1`, `SRR2589044_2` |
| Per tile sequence quality | `SRR2584863_2`, `SRR2589044_2` |
| Per base sequence content | `SRR2584863_2`, `SRR2584866_1`, `SRR2589044_2` |
| Adapter content | `SRR2584866_1`, `SRR2584866_2`, `SRR2589044_1`, `SRR2589044_2` |

## Step: Save the results.

The first read decoded base by base, the basic statistics of each file, the quality at each
position of each file, and each module's verdict on each file, one column a file.

## Common mistakes

- **Reading `#` as bad in every file.** In Phred+33 it is 2; in the old Solexa and Illumina
  1.3 to 1.7 encodings the symbols start at 64, and `#` is not a quality at all. FastQC names
  the encoding it found; check it before trusting the scores.
- **Taking FAIL as "throw the file away".** FastQC's limits are made for a typical whole-genome
  library. All six files hold usable reads; the failures say what to trim.
- **Looking only at the first file of a pair.** The second reads of a pair are often worse,
  as two of these are.

## Your own data

1. Look at the first and last records of each file, to see the encoding and that it is not cut
   short.
2. Run FastQC on every file, and keep the reports beside the data.
3. Put the verdicts side by side, and decide what to trim from the modules that fail.

## Exercises

1. What is the last read of `SRR2584863_1`, and how sure was the sequencer of its bases?
2. Which file is the smallest, and which the largest, in mebibytes as `ls -l -h` gives them?
3. Which file looks best in per base sequence quality, and which worst?
4. Which files fail at least one of FastQC's tests, and how many?

## Results

FastQC, BioLang, and the R and Python programs give the same numbers and verdicts: every
statistic, every position's quality to the last digit, and all 66 verdicts. The 12 failures
are the 12 lines of the course's own solution.
