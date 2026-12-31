# Order, join and split, with BioToolX.
set -e
export LC_ALL=C
mkdir -p out

# Why does the order matter?
biotoolx samtools view -H data/virus-unsorted.bam | grep @HD
biotoolx samtools sort --no-PG -O sam -o out/sorted.sam data/virus-unsorted.bam
cut -f 1-6 out/sorted.sam | sed -n '4,8p'

# How do the two reads of a pair come together?
biotoolx samtools sort -n --no-PG -O sam -o out/names.sam data/human1.bam
biotoolx samtools collate --no-PG --output-fmt sam -o out/pairs.sam data/human1.bam
sort out/pairs.sam > out/pairs-sorted.txt
grep -v "^@" out/pairs.sam | cut -f 1 | uniq -c | awk '{ print $1 }' | sort | uniq -c

# How are two samples put into one file?
biotoolx samtools merge --no-PG -f -O sam -o - data/human1.bam data/human2.bam | grep -v "^@PG" > out/both.sam
biotoolx samtools view -c out/both.sam
biotoolx samtools cat --no-PG -o out/cat.bam data/human1.bam data/human2.bam
biotoolx samtools view -c out/cat.bam

# And how are they taken apart again?
biotoolx samtools split --no-PG -f 'out/%!.sam' --output-fmt sam out/both.sam
wc -l out/1.sam out/2.sam

# How is a file indexed?
biotoolx samtools view --no-PG -b -o out/both.bam out/both.sam
biotoolx samtools index out/both.bam
biotoolx samtools view -c out/both.bam chr22:4000-5000 > out/region.txt
cat out/region.txt

# How is the name of a sample put right?
biotoolx samtools addreplacerg --no-PG -r '@RG\tID:one\tSM:patient1' -O sam -o out/named.sam data/human1.bam
grep "^@RG" out/named.sam
biotoolx samtools view -H --no-PG data/human1.bam | sed 's/SM:testN/SM:normal/' > out/new-header.sam
biotoolx samtools reheader -P out/new-header.sam data/human1.bam > out/renamed.bam
biotoolx samtools samples out/renamed.bam > out/renamed.txt
cat out/renamed.txt

# How do I get back to the reads as they were sequenced?
biotoolx samtools reset --no-PG -O sam -o out/raw.sam data/human1.bam
grep -v "^@" out/raw.sam | cut -f 1-9 | head -3

# The numbers that the page compares.
{
  echo question,value
  echo "first_position,$(grep -v '^@' out/sorted.sam | head -1 | cut -f 4)"
  echo "names_with_two_lines,$(grep -v '^@' out/names.sam | cut -f 1 | uniq -c | awk '$1 == 2' | wc -l | tr -d ' ')"
  echo "names_with_three_lines,$(grep -v '^@' out/names.sam | cut -f 1 | uniq -c | awk '$1 == 3' | wc -l | tr -d ' ')"
  echo "both_samples,$(grep -vc '^@' out/both.sam)"
  echo "sample_1,$(grep -vc '^@' out/1.sam)"
  echo "sample_2,$(grep -vc '^@' out/2.sam)"
  echo "in_region,$(cat out/region.txt)"
  echo "reads_as_sequenced,$(grep -vc '^@' out/raw.sam)"
} > answers.csv
cat answers.csv
