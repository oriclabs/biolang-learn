# How deep, how even, with BioToolX.
set -e
export LC_ALL=C
mkdir -p out

# What does a summary say?
biotoolx samtools stats data/HG00349.bam | grep -v "^#" > out/stats.txt
grep "^SN" out/stats.txt | cut -f 2- | head -12

# How deep is each base?
for i in 140 141 142 143 144 145 146 147 148 149; do printf 'chr20\t%d0000\t%d0000\n' $i $((i + 1)); done > out/window.bed
biotoolx samtools depth -a -b out/window.bed data/HG00349.bam > out/depth.txt
awk '{ sum += $3 } END { print sum / NR }' out/depth.txt

# How evenly is the genome covered?
biotoolx samtools coverage data/human1.bam data/human2.bam > out/coverage.txt
cat out/coverage.txt
biotoolx samtools coverage -A -w 60 data/human1.bam > out/coverage-drawn.txt
cat out/coverage-drawn.txt

# How many reads of each person lie on each part?
for f in data/HG*.bam; do biotoolx samtools view --no-PG -b -o out/$(basename $f) $f; biotoolx samtools index out/$(basename $f); done
biotoolx samtools bedcov out/window.bed out/HG*.bam > out/bedcov.txt
cat out/bedcov.txt

# Which bases do the reads show at one place?
biotoolx samtools mpileup -f data/chr22.fa data/human1.bam data/human2.bam 2> /dev/null > out/pileup.txt
awk '$4 > 20' out/pileup.txt | cut -c1-90 | head -3

# What takes the room in a CRAM file?
biotoolx samtools cram-size data/human1.cram > out/cram.txt
cat out/cram.txt

# The numbers that the page compares.
{
  echo question,value
  echo "sequences,$(grep '^SN.sequences:' out/stats.txt | cut -f 3)"
  echo "mapped,$(grep '^SN.reads mapped:' out/stats.txt | cut -f 3)"
  echo "mean_depth,$(awk '{ sum += $3 } END { printf "%.4f", sum / NR }' out/depth.txt)"
  echo "covered_bases,$(sed -n 2p out/coverage.txt | cut -f 5)"
  echo "bases_in_first_part,$(awk 'NR <= 10000 { sum += $3 } END { print sum }' out/depth.txt)"
  echo "reads_in_cram,$(awk '/Number of sequences/ { print $4 }' out/cram.txt)"
} > answers.csv
cat answers.csv
