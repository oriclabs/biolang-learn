# Duplicates and differences

**The question.** Before sequencing, DNA is copied many times. Which reads are copies of the same
molecule, and where do reads differ from the genome?

**Why it matters.** An error made in an early copy appears in all its copies and then looks like a
variant with good support. Counting copies as one removes that false support.

**The goal.** Mark copies in four steps, compare with the older way, note each difference from the
genome, and prove at the end that no read was lost.

## What you will learn

- Why marking copies takes four commands, and what each adds.
- Why copies are marked and not removed.
- How a checksum shows that a chain of steps kept every read.

## Data

Small public test files of the nf-core project, made from real reads.

| File | What it holds |
|---|---|
| `human1.bam` | reads of a sample on a part of chromosome 22 |
| `chr22.fa` | that part of the genome, 40,001 bases |

## Step: Which reads are copies of one another?

Two pairs are copies if both ends lie at the same places. `collate` brings the pairs together,
`fixmate -m` writes into each read where its mate ends, `sort` orders by position, and `markdup`
compares. Here 1,656 of 5,640 reads are copies, which is a lot. The sample is from a small targeted
region, where many molecules start at the same place.

## Step: Should they be removed?

Usually not. A marked read has flag 1024 and later programs skip it, while the file still holds
everything. `-r` removes them if space matters more.

## Step: What did the older command do?

`rmdup` looks at the ends of each pair in a simpler way and keeps 3,992 lines instead of 3,988. It is
there for old workflows; use `markdup` for new ones.

## Step: Where do the reads differ from the genome?

`calmd` writes the tag `MD`. `MD:Z:143` means 143 bases, all as in the genome. With `-e`, equal bases
become `=`, so the differences stand out.

## Step: Did a step lose or change any read?

`checksum` adds up names, bases and qualities in a way that does not depend on their order. The sums
before and after four steps are the same, so nothing was lost or changed on the way.
