# First steps, with the original programs.
set -e
export LC_ALL=C
mkdir -p out

# Is it there?
samtools --version | head -1
bedtools --version

# Do I have to learn new commands?
samtools flagstat data/human1.bam > out/flagstat.txt
head -1 out/flagstat.txt
bedtools merge -i data/chr22.bed12 > out/merged.bed
cat out/merged.bed

# What can a command do?
samtools flagstat 2>&1 | head -5

# How do commands work together?
samtools view -u -q 30 --no-PG data/human1.bam | samtools sort -n --no-PG -O sam -o out/sure.sam -
grep -vc "^@" out/sure.sam

# How do I run a command on many files?
for n in 1 2; do samtools view -c -q 30 -o out/human$n.txt data/human$n.bam; done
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
