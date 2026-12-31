# Duplicates and differences, with BioToolX.
set -e
export LC_ALL=C
mkdir -p out

# Which reads are copies of one another?
biotoolx samtools collate --no-PG --output-fmt sam -o out/collated.sam data/human1.bam
biotoolx samtools fixmate --no-PG -m -O sam out/collated.sam out/fixed.sam
biotoolx samtools sort --no-PG -O sam -o out/fixed-sorted.sam out/fixed.sam
biotoolx samtools markdup --no-PG -s -O sam out/fixed-sorted.sam out/marked.sam 2>&1 | grep -v COMMAND > out/duplicates.txt
cat out/duplicates.txt
biotoolx samtools view -c -f 1024 out/marked.sam

# Should they be removed?
biotoolx samtools markdup --no-PG -r -O sam out/fixed-sorted.sam out/removed.sam
biotoolx samtools view -c out/removed.sam

# What did the older command do?
biotoolx samtools rmdup data/human1.bam out/rmdup.bam 2> /dev/null
biotoolx samtools view out/rmdup.bam > out/rmdup.sam
wc -l < out/rmdup.sam

# Where do the reads differ from the genome?
biotoolx samtools calmd --no-PG data/human1.bam data/chr22.fa 2> /dev/null > out/calmd.sam
grep -v "^@" out/calmd.sam | grep -o "MD:Z:[^	]*" | sort | uniq -c | sort -nr | head -3
biotoolx samtools calmd --no-PG -e data/human1.bam data/chr22.fa 2> /dev/null | grep -v "^@" | cut -f 10 | head -2 > out/equals.txt
cat out/equals.txt

# Did a step lose or change any read?
biotoolx samtools checksum data/human1.bam | grep -v "^#.*file" > out/before.txt
biotoolx samtools checksum out/fixed-sorted.sam | grep -v "^#.*file" > out/after.txt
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
