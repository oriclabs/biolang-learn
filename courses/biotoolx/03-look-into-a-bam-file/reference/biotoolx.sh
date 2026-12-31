# Look into a BAM file, with BioToolX.
set -e
export LC_ALL=C
mkdir -p out

# What does the file say about itself?
biotoolx samtools head data/human1.bam > out/header.txt
cat out/header.txt | cut -c1-100
biotoolx samtools samples -h data/human1.bam data/human2.bam data/HG00349.bam > out/samples.txt
cat out/samples.txt

# What does one read look like?
biotoolx samtools view data/human1.bam | head -3 > out/first.sam
cut -c1-100 out/first.sam

# What does the number in the second column mean?
biotoolx samtools flags 99 > out/flags.txt
biotoolx samtools flags 1024 >> out/flags.txt
cat out/flags.txt

# Is the file whole?
biotoolx samtools quickcheck -v data/human1.bam data/human2.bam data/virus.bam && echo "all whole" > out/check.txt
head -c 100000 data/human1.bam > out/cut.bam
biotoolx samtools quickcheck out/cut.bam || echo "cut.bam is damaged" >> out/check.txt
cat out/check.txt

# How many reads are mapped, and where?
biotoolx samtools flagstat data/human1.bam > out/flagstat.txt
cat out/flagstat.txt
cp data/human1.bam out/human1.bam
biotoolx samtools index out/human1.bam
biotoolx samtools idxstats out/human1.bam > out/idxstats.txt
cat out/idxstats.txt

# Which reads do I want to see?
biotoolx samtools view -c -q 30 -F 0x904 data/human1.bam > out/counts.txt
biotoolx samtools view -c -e 'length(seq) >= 100 && [NM] == 0' data/human1.bam >> out/counts.txt
biotoolx samtools view out/human1.bam chr22:4000-5000 > out/region.sam
wc -l < out/region.sam >> out/counts.txt
cat out/counts.txt

# How do the reads lie on the genome?
biotoolx samtools tview -d T -w 100 -p chr22:4250 out/human1.bam data/chr22.fa > out/tview.txt
head -12 out/tview.txt

# The numbers that the page compares.
{
  echo question,value
  echo "reads,$(awk 'NR == 1 { print $1 }' out/flagstat.txt)"
  echo "mapped,$(cut -f 3 out/idxstats.txt | head -1)"
  echo "properly_paired,$(awk '/properly paired/ { print $1 }' out/flagstat.txt)"
  echo "sure_and_primary,$(sed -n 1p out/counts.txt)"
  echo "long_without_differences,$(sed -n 2p out/counts.txt)"
  echo "in_region,$(sed -n 3p out/counts.txt | tr -d ' ')"
} > answers.csv
cat answers.csv
