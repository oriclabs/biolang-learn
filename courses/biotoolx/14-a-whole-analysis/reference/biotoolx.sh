# A whole analysis, checked against published numbers, with BioToolX.
set -e
export LC_ALL=C
mkdir -p out

# Is this the file that was published?
md5sum < data/encode.bam | cut -c1-32 > out/md5.txt
cat out/md5.txt
biotoolx samtools quickcheck data/encode.bam && echo "whole"

# Do the counts agree with the published ones?
biotoolx samtools flagstat data/encode.bam > out/flagstat.txt
cat out/flagstat.txt

# Which reads can be placed for sure?
biotoolx samtools view --no-PG -b -F 0x904 -q 30 -o out/sure.bam data/encode.bam
biotoolx samtools index out/sure.bam
biotoolx samtools view out/sure.bam > out/sure.txt
wc -l < out/sure.txt

# On which chromosomes do they lie?
biotoolx samtools idxstats out/sure.bam > out/idxstats.txt
sort -k3,3nr out/idxstats.txt | head -5
head -25 out/idxstats.txt > out/chromosomes.txt
biotoolx plot idxstats out/chromosomes.txt title="Reads on each chromosome" -o chromosomes.svg

# Which stretches of the genome do they cover?
biotoolx bedtools bamtobed -split -i out/sure.bam | biotoolx bedtools sort -i - | biotoolx bedtools merge -i - -c 1 -o count > out/covered.bed
wc -l < out/covered.bed
sort -k4,4nr -k1,1 -k2,2n out/covered.bed | head -3

# How does all of it run as one?
biotoolx "samtools view -u -F 0x904 -q 30 data/encode.bam | bedtools bamtobed -split -i - | bedtools sort -i - | bedtools merge -i - -c 1 -o count > out/one-line.bed"
cmp out/covered.bed out/one-line.bed && echo "the same"

# The numbers that the page compares.
{
  echo question,value
  echo "lines,$(awk 'NR == 1 { print $1 }' out/flagstat.txt)"
  echo "mapped,$(awk '$4 == "mapped" { print $1; exit }' out/flagstat.txt)"
  echo "properly_paired,$(awk '/properly paired/ { print $1 }' out/flagstat.txt)"
  echo "sure_reads,$(wc -l < out/sure.txt | tr -d ' ')"
  echo "on_chr1,$(awk '$1 == "chr1" { print $3 }' out/idxstats.txt)"
  echo "stretches,$(wc -l < out/covered.bed | tr -d ' ')"
  echo "bases,$(awk '{ n += $3 - $2 } END { print n }' out/covered.bed)"
} > answers.csv
cat answers.csv
