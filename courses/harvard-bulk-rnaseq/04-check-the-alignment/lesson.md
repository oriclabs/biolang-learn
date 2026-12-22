# Align reads with STAR, and check where they fall

**The question.** Salmon told us which transcript a read fits. It can't tell us about reads that fall outside the genes, or whether a gene is covered from end to end. Are these good libraries?

**Why it matters.** Reads between the genes can mean that DNA got into the tube. Reads piled up at one end of the genes can mean broken RNA. You want to know that before you compare samples.

**The goal.** Follow the alignment and Qualimap lesson of Harvard's bulk RNA-seq course. Place the reads of six samples on the genome with STAR, then check two of them with Qualimap, next to the report of the full sample.

## What you will learn

- What an aligner does that Salmon doesn't.
- How to read a CIGAR, the short code that says how a read lines up.
- What shares of exonic, intronic and intergenic reads to expect.
- What 5' and 3' bias are.

## Before you start

STAR and Qualimap run in containers. Install [Docker](https://docs.docker.com/get-docker/) or [Podman](https://podman.io/) and start it. Give it at least 3.5 GB of memory and 5 GB of disk.

## Data

| File | What it holds |
|---|---|
| `unix_lesson.zip` | The course's files: reads of six samples, chromosome 1 and its genes. 169 MB, and 613 MB unpacked |
| `full_qualimap.zip` | The course's Qualimap report of all reads of `Mov10_oe_1`, on the whole genome |
| `mouse_mov10.fa` | The mouse messenger RNA of Mov10, for exercise 3 |

## Step: Unpack the reads and the genome.

These are the files of the last two lessons. The genome is human chromosome 1, in the version hg19.

## Step: Build the genome index.

STAR first turns the genome into an index. It also reads the gene file, so that it knows where the introns are.

The course uses a ready-made index of the whole genome, which needs about 30 GB of memory. Chromosome 1 fits on a laptop, and `--genomeSAsparseD 4` makes the index smaller still. The price is some speed. `--sjdbOverhang` is the read length less one.

## Step: Align the reads of every sample.

| Option | What it does |
|---|---|
| `--outSAMtype BAM SortedByCoordinate` | Writes a BAM file, sorted by place in the genome |
| `--outSAMunmapped Within` | Keeps the reads without a place in the same file |
| `--outSAMattributes Standard` | Adds the usual notes to each read |

A BAM file is a compressed SAM file: one line for each place a read was put, with the read, its place and its CIGAR. The other file to know is `Log.final.out`, the summary.

## Step: See how many reads found a place.

In the controls, 92.5% of the reads have exactly one place. The course calls 75% good, and starts looking for trouble below 60%. In the Mov10 samples it is 88 to 89%, and 9 to 10% have no place at all, against 5% in the controls.

You know why from the last lesson: the added gene is a mouse gene, and this genome is human. Exercise 3 proves it.

These percentages are higher than Salmon's 63 to 74%. STAR searches the whole chromosome, and Salmon only the transcripts.

## Step: Look at a read that spans an intron.

RNA has its introns cut out. So a read can start in one exon and end in the next, and in the genome those two parts lie apart. An RNA-seq aligner has to allow for that.

The first such read has the CIGAR `87M92N13M`: 87 bases line up, 92 bases of the genome are skipped, and 13 more line up. The skipped part is the intron. One line in five has one.

The place where two exons meet is a junction. Qualimap's report sorts them into known ones, which are in the gene file, and new ones. Nearly all should be known: see exercise 1.

## Step: Run Qualimap on two samples.

Qualimap compares the BAM file with the genes. `-p strand-specific-reverse` says how the library was made. Salmon found the same in the last lesson, and called it `SR`. `-a proportional` shares out a read with several places.

## Step: See where the reads fall.

![Percent of alignments in exons, introns and between genes](figures/origin.svg)

| Place | Expect | If there is much more |
|---|---|---|
| Exons | Over 60% | |
| Introns | 20 to 30% | RNA that was not finished yet. Normal if ribosomal RNA was removed instead of picking RNA by its poly(A) tail |
| Between genes | The rest | If all three are about equal, suspect DNA in the sample |

Between 70 and 73% of our reads fall in exons, in the small files as in the full one. That's good.

## Step: Follow the coverage along the genes.

Qualimap cuts every gene into 100 equal parts and counts the reads in each. We divide by the average, so that a small file and a full one can be compared.

![Coverage from the start to the end of the genes](figures/coverage.svg)

The full sample gives a smooth hill: even in the middle and low at both ends, as it should be. Our small files jump up and down, because a few strongly used genes supply most of their reads.

Qualimap sums this up in three numbers. **5' bias** compares the first 100 bases of a gene with the whole gene, and **3' bias** the last 100. The third, **5'-3' bias**, compares the two ends. It isn't simply the first number divided by the second. It should be near 1, and the full sample has 1.09. Below 0.5 or above 2, look closer. The small files give 1.67 and 1.33: one more reason to judge a library by all its reads.

A library made from poly(A) tails often has more reads at the 3' end. If they are nearly all there, the RNA was probably broken before it was sequenced.

## Common mistakes

- **Mixing versions of the genome.** The index, the gene file and everything after must be the same version, such as hg19 or GRCh38, and name the chromosomes in the same way.
- **An aligner that doesn't know introns.** Use STAR or HISAT2 for RNA. BWA is for DNA.
- **Judging bias on a sample of the reads.** See above.
- **Default options for other species.** STAR is set up for mammals. For yeast or plants, lower the longest intron it accepts.

## Your own data

You don't need STAR for the counts: Salmon has made them. You need it for these checks, or to look at reads in a genome browser. For a whole human genome, use a computer or cluster with 32 GB of memory.

## Exercises

1. How many of the splices in `Mov10_oe_1` are at a junction that the gene file knows?
2. How long are the introns that the reads of `Mov10_oe_1` skip: the middle one and the longest? Do you believe the longest?
3. How many reads without a place come from mouse Mov10, in `Irrel_kd_1` and in `Mov10_oe_1`?
