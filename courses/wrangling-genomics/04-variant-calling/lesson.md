# Where do the clones differ from their ancestor?

**The question.** The Ara-3 population evolved from one ancestor, REL606, for 50,000
generations. Which bases of the clone sampled at generation 50,000 now differ from that
ancestor's genome?

**Why it matters.** Each difference is a mutation the population picked up along the way. Some
are why the clones grow differently, and their number over time is what the experiment
measures. Finding them is the reason the reads were checked and trimmed in the last two
lessons.

**The goal.** Run the course's workflow on one clone, `SRR2584866`. Align its reads to the
REL606 genome with bwa, then sort and check the alignments with samtools. Call the variants
with bcftools and filter them. Then look at one of them.

## What you will learn

- Why the genome is indexed before reads are aligned to it, and what a SAM and a BAM file hold.
- How bcftools turns the reads piled up at each position into variant calls, and what a VCF
  file holds.
- Why variants are filtered, and how the ratio of transitions to transversions tells whether
  the filtering helped.
- How to run each tool in a container, at a version fixed for good.

## Data

The genome of REL606 from NCBI, and the course's small set of trimmed reads: 175,000 pairs of
each clone, cut from the trimmed files of the last lesson so the workflow runs in minutes.

| File | What it holds |
|---|---|
| `ecoli_rel606.fasta.gz` | The REL606 genome, one sequence, `CP000819.1`, 4,629,812 bases |
| `sub.tar.gz` | `SRR2584863`, `SRR2584866` and `SRR2589044`: `_1.trim.sub.fastq` and `_2.trim.sub.fastq` for each |

## The tools

The course runs bwa 0.7.17, samtools 1.9 and bcftools 1.8, installed on its cloud machine.
Here each runs in its own [BioContainers](https://biocontainers.pro/) image at that version, so
the commands, and what they print, are the course's. BioLang's `tool_pull()` fetches each image
and `container_run()` runs one command in it, with the lesson's folder mounted as the working
folder. You need Docker or Podman, installed and started.

BioLang then reads what the tools write and checks them: the flag counts, the depth at each
position, the variants and their transitions and transversions.

## Step: Download the reference genome.

NCBI's file is gzipped; the course unpacks it into `data/ref_genome`. Its one sequence is
`CP000819.1`, *Escherichia coli B str. REL606, complete genome*, 4,629,812 bases. The VCF files
later name the chromosome by that identifier.

## Step: Unpack the small trimmed reads.

The archive holds a folder `sub`, which the course renames to `data/trimmed_fastq_small`: six
FASTQ files of 52 to 58 MiB, uncompressed.

## Step: Make the results folders.

One folder for each kind of file the workflow writes: `results/sam`, `results/bam`,
`results/bcf` and `results/vcf`.

## Step: Find the tools.

`container_available()` finds the container runtime. `tool_pull()` fetches each image from
Quay's BioContainers repository, pinned to a build of the course's version. `run` is the
lesson's own helper: it runs one command in a tool's image and stops when the tool fails. Perl
is there for one script that comes with bcftools.

## Step: Index the reference genome.

bwa builds its index once for each genome: five files beside the FASTA (`.amb`, `.ann`, `.bwt`,
`.pac` and `.sa`). They let it find where a read could come from without searching the whole
genome. It takes about a second for this genome.

## Step: Align the reads to the reference genome.

`bwa mem` aligns each pair of reads and writes a SAM file, one line for each alignment. Its
messages describe the pairs it saw, as in the course. Of the first batch, 36,728 pairs face each
other (FR), as Illumina pairs should. The SAM file holds 351,169 alignments: the 350,000 reads,
and 1,169 more for reads whose parts align in two places.

## Step: Convert the SAM file to BAM.

`samtools view -S -b` writes the same alignments as BAM, a compressed binary file: 41.6 MiB
against 124.5 MiB of SAM.

## Step: Sort the BAM file by coordinates.

bwa writes the alignments in the order of the reads. Most tools that follow want them in the
order of the genome. After `samtools sort` the alignments run from position 1 to 4,629,743, and
the 66 reads that did not align come last.

## Step: Count the alignments with flagstat.

Each alignment has a flag, a number whose bits say what it is: paired, mapped, the first or the
second read, properly paired, secondary or supplementary. `samtools flagstat` counts them. Its
numbers are the course's: 351,103 of 351,169 alignments mapped (99.98%), and 346,688 properly
paired (99.05%). BioLang's `flagstat()` counts the same flags read from the BAM file and gets
the same numbers.

## Step: Calculate the read coverage of positions in the genome.

`bcftools mpileup` piles up the reads at each position of the genome and writes, for each one,
how likely each possible base is. The raw BCF file is 73.9 MiB.

BioLang's `pileup()` gives the bases at each position, as `samtools depth` counts them. The mean
depth is 9.97 reads. 4,306,683 of the 4,629,812 positions are covered by at least one read
(93.02%): this is a small subset of the reads.

## Step: Detect the single nucleotide variants.

`bcftools call --ploidy 1 -m -v` decides at each position whether the reads differ from the
genome. `--ploidy 1` because *E. coli* has one copy of its genome. `-m` is the multiallelic
caller, and `-v` keeps only the positions that differ. It calls 777 variants: 686 SNPs and 91
indels.

## Step: Filter and report the SNV variants in variant calling format.

`vcfutils.pl varFilter` removes calls that fail any of its rules: too few reads, low mapping
quality, too close to an indel, or too few reads with the other base. 766 variants are left, as
in the course.

All 11 calls it removes fail one rule: fewer than 2 reads with the alternate base, counted from
`DP4`, the reads with the reference and the alternate base on each strand. Each rests on a single
read with the alternate base. Keeping the calls with at least 2 such reads gives the same 766 variants.

## Step: Compare transitions and transversions.

A transition swaps a purine for a purine (A and G) or a pyrimidine for a pyrimidine (C and T);
a transversion swaps one kind for the other. Real mutations are mostly transitions, so errors
lower the ratio of transitions to transversions. `bcftools stats` gives 628 transitions and 58
transversions before filtering (10.83), and 621 and 54 after (11.50), as the course shows.
BioLang's count of the same SNPs, with `is_transition()` and `tstv_ratio()`, agrees.

## Step: Explore the VCF format.

A VCF file starts with header lines (`##`). They give the format's version, the chromosome and
its length, the version of bcftools, and the commands that made the file: 28 lines here. Then
comes one line for each variant:

| Column | What it holds |
|---|---|
| `CHROM`, `POS` | Where the variant is |
| `ID` | `.` until the variant is annotated |
| `REF`, `ALT` | The genome's base and the sample's |
| `QUAL` | How sure the caller is that the variant is real, as a Phred score |
| `FILTER` | `.`, as no filter has marked the variants |
| `INFO` | Measures of the site: `DP` the depth, `DP4` the reads by base and strand, `MQ` the mapping quality |
| `FORMAT` and the sample | `GT`, the genotype (1, the alternate base, for each variant here) and `PL`, the likelihoods of each genotype |

The first twelve are the course's, from `1521 C>T` (QUAL 207, 9 reads) to `64042 G>A`.

## Step: Index the BAM file.

`samtools index` writes `SRR2584866.aligned.sorted.bam.bai`, 13,152 bytes. With it a program
reads only the alignments of a region, as the next two steps do, instead of the whole file.

## Step: View the alignment with tview.

`samtools tview` shows the reads under the genome in the terminal. The first line gives the
positions, the second the genome's bases, the third the reads' consensus. Below it, each read: a
`.` or `,` where it matches the genome on the forward or reverse strand, the base where it does
not. tview waits for keys; `-d T` prints the screen as text instead, here from position
4,377,235.

The course's exercise asks for the variant at 4,377,265. Every one of the 16 reads there holds a
G, where the genome has an A. This variant is in *mutL*, a gene of DNA mismatch repair, and may
have made this clone a mutator.

## Step: Draw the alignment as IGV shows it.

IGV is a desktop genome browser: the course copies the BAM, its index, the genome and the VCF
file to a laptop and opens them there. This step draws IGV's tracks around 4,377,265 from the
same files with `track_plot()`. The filtered variants come first, then the depth at each
position, then the 25 reads that reach into the window, as arrows along their strand. The depth
rises to 16 at the variant.

## Step: Save the results.

flagstat's counts beside the same counts from the flags, the transitions and transversions
before and after filtering, the 766 filtered variants, the 11 that were removed, and the depth
around the variant.

## Common mistakes

- **Aligning to a genome that was not indexed, or indexed by another aligner.** bwa needs its
  own five index files beside the FASTA.
- **Calling variants from an unsorted BAM file.** bcftools and samtools' region reads need the
  alignments in the order of the genome, and an index for regions.
- **Leaving out `--ploidy 1` for a bacterium.** With the default of two copies, bcftools looks
  for heterozygous sites, which a haploid genome cannot have.
- **Taking every call as real.** Calls resting on one or two reads are often errors: filter
  them, and check that the Ts/Tv ratio goes up.

## Your own data

1. Use the genome your samples came from, or their closest relative, and index it once.
2. Align, sort and index each sample, and read `flagstat`: a low share mapped means the wrong
   genome or contaminated reads.
3. Set `--ploidy` to your organism's, call, filter, and compare Ts/Tv before and after.
4. Pin the tools' versions, as the images here are, so the same commands give the same calls
   next year.

## Exercises

1. We saved the genome as `data/ecoli_rel606.fasta.gz`. What is its real name?
2. How many variants are in the filtered VCF file?
3. What variant is at position 4,377,265, and what is the genome's own base there?

## Results

bwa, samtools and bcftools, at the course's versions, give the course's numbers: 351,169
alignments, 777 variants called and 766 after filtering, Ts/Tv 10.83 and 11.50. BioLang reads
their files and agrees on every count: the flags, the variants, the transitions and the bases at
4,377,265. Its depth at each position equals `samtools depth`.
