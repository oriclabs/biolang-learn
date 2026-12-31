# Duplicates and differences, with the original programs.
set -e
export LC_ALL=C
mkdir -p out

# Which reads are copies of one another?
samtools collate --no-PG --output-fmt sam -o out/collated.sam data/human1.bam
samtools fixmate --no-PG -m -O sam out/collated.sam out/fixed.sam
samtools sort --no-PG -O sam -o out/fixed-sorted.sam out/fixed.sam
samtools markdup --no-PG -s -O sam out/fixed-sorted.sam out/marked.sam 2>&1 | grep -v COMMAND > out/duplicates.txt
cat out/duplicates.txt
samtools view -c -f 1024 out/marked.sam

# Should they be removed?
samtools markdup --no-PG -r -O sam out/fixed-sorted.sam out/removed.sam
samtools view -c out/removed.sam

# What did the older command do?
samtools rmdup data/human1.bam out/rmdup.bam 2> /dev/null
samtools view out/rmdup.bam > out/rmdup.sam
wc -l < out/rmdup.sam

# Where do the reads differ from the genome?
samtools calmd --no-PG data/human1.bam data/chr22.fa 2> /dev/null > out/calmd.sam
grep -v "^@" out/calmd.sam | grep -o "MD:Z:[^	]*" | sort | uniq -c | sort -nr | head -3
samtools calmd --no-PG -e data/human1.bam data/chr22.fa 2> /dev/null | grep -v "^@" | cut -f 10 | head -2 > out/equals.txt
cat out/equals.txt

# Did a step lose or change any read?
samtools checksum data/human1.bam | grep -v "^#.*file" > out/before.txt
samtools checksum out/fixed-sorted.sam | grep -v "^#.*file" > out/after.txt
cat out/before.txt
cmp out/before.txt out/after.txt && echo "no read lost"

# The numbers that the page compares.
{
  echo question,value
  echo "marked,$(grep -v '^@' out/marked.sam | awk 'int($2 / 1024) % 2' | wc -l | tr -d ' ')"
  echo "left_by_markdup,$(grep -vc '^@' out/removed.sam)"
  echo "left_by_rmdup,$(wc -l < out/rmdup.sam | tr -d ' ')"
  echo "143_bases_all_equal,$(tr '\t' '\n' < out/calmd.sam | grep -cx 'MD:Z:143')"
} > answers.csv
cat answers.csv
