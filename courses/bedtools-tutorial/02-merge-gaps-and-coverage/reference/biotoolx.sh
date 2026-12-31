#!/bin/sh
# Merging, gaps and coverage of the exons, with BioToolX.
set -e
mkdir -p out

# Which stretches do the exons cover?
biotoolx bedtools merge -i data/exons.bed > out/merged.bed
head -5 out/merged.bed

# How many exons went into each stretch?
biotoolx bedtools merge -i data/exons.bed -c 1 -o count > out/counted.bed
head -5 out/counted.bed

# What if stretches close together count as one?
biotoolx bedtools merge -i data/exons.bed -d 1000 -c 1 -o count > out/near.bed
head -5 out/near.bed

# Which exons were merged?
biotoolx bedtools merge -i data/exons.bed -d 90 -c 1,4 -o count,collapse > out/named.bed
head -5 out/named.bed

# Which parts of the genome hold no exon?
biotoolx bedtools complement -i data/exons.bed -g data/genome.txt > out/non-exonic.bed
head -5 out/non-exonic.bed

# How much of the genome is covered once, twice or more?
biotoolx bedtools genomecov -i data/exons.bed -g data/genome.txt > out/depths.txt
grep "^genome" out/depths.txt | head -6

# Where is the genome covered, and how deep?
biotoolx bedtools genomecov -i data/exons.bed -g data/genome.txt -bg > out/depth.bedgraph
head -5 out/depth.bedgraph

# Which CpG islands lie where at least ten exons do?
awk '$4 >= 10' out/depth.bedgraph | biotoolx bedtools merge -i - | biotoolx bedtools intersect -a data/cpg.bed -b - -u > out/busy.bed
head -5 out/busy.bed

# The counts of each result, which the page compares.
told() { awk -F'\t' -v question="$1" "$2 { lines++; bases += \$3 - \$2 } END { print question \",\" lines+0 \",\" bases+0 }" "$3"; }
{
  echo question,lines,bases
  told merged '' out/merged.bed
  told several_exons '$4 > 1' out/counted.bed
  told within_1000 '' out/near.bed
  told within_90 '' out/named.bed
  told no_exon '' out/non-exonic.bed
  for d in 1 2 3 4 5; do told "depth_$d" "\$4 == $d" out/depth.bedgraph; done
  told covered '' out/depth.bedgraph
  told busy_islands '' out/busy.bed
} > stretches.csv
cat stretches.csv
