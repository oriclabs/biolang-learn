# First steps, with BioToolX.
set -e
export LC_ALL=C
mkdir -p out

# Is it there?
biotoolx --version

# Do I have to learn new commands?
biotoolx samtools flagstat data/human1.bam > out/flagstat.txt
head -1 out/flagstat.txt
biotoolx bedtools merge -i data/chr22.bed12 > out/merged.bed
cat out/merged.bed

# What can a command do?
biotoolx help depth
biotoolx samtools flagstat --help

# How do commands work together?
biotoolx samtools view -u -q 30 --no-PG data/human1.bam | biotoolx samtools sort -n --no-PG -O sam -o out/sure.sam -
grep -vc "^@" out/sure.sam
# The same as one argument in quotes, which works in every shell, also in PowerShell.
biotoolx "samtools view -u -q 30 --no-PG data/human1.bam | samtools sort -n --no-PG -O sam -o out/quoted.sam -"
cmp out/sure.sam out/quoted.sam && echo "the same"

# How do I run a command on many files?
biotoolx samtools view --each 'data/human*.bam' -c -q 30 -o 'out/{name}.txt'
head -1 out/human1.txt out/human2.txt

# The numbers that the page compares.
{
  echo question,value
  echo "lines,$(awk 'NR == 1 { print $1 }' out/flagstat.txt)"
  echo "stretches_with_genes,$(wc -l < out/merged.bed | tr -d ' ')"
  echo "sure_reads,$(grep -vc '^@' out/sure.sam)"
  echo "sure_in_sample_1,$(tr -d ' ' < out/human1.txt)"
  echo "sure_in_sample_2,$(tr -d ' ' < out/human2.txt)"
} > answers.csv
cat answers.csv
