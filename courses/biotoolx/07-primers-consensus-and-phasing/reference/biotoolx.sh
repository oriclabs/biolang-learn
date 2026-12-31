# Primers, consensus and phasing, with BioToolX.
set -e
export LC_ALL=C
mkdir -p out

# Which part of a read is primer?
sed 's/MN908947.3/MT192765.1/' data/primers.bed > out/primers.bed
biotoolx samtools ampliconclip --no-PG --both-ends --strand -b out/primers.bed -f out/clipped.txt -O sam -o out/clipped.sam data/virus.bam
sed -i 1d out/clipped.txt
cat out/clipped.txt

# How well is each amplicon covered?
biotoolx samtools sort --no-PG -o out/clipped.bam out/clipped.sam
biotoolx samtools ampliconstats out/primers.bed out/clipped.bam | grep -v '^SS.*\(Samtools version\|Command line\)' > out/amplicons.txt
grep "^SS\|^FREADS" out/amplicons.txt | cut -c1-120

# Which sequence did the patient's virus have?
biotoolx samtools consensus -f fasta data/virus.bam -o out/consensus.fa
grep -v ">" out/consensus.fa | fold -w 1 | sort | uniq -c
biotoolx samtools consensus -f pileup data/virus.bam > out/consensus.pileup
sed -n '100,102p' out/consensus.pileup

# Which genome does a file need?
biotoolx samtools calmd --no-PG -b data/virus.bam data/virus.fa 2> /dev/null > out/md.bam
biotoolx samtools reference -q out/md.bam -o out/reference.fa
grep -v ">" out/reference.fa | fold -w 1 | sort | uniq -c

# Which letters lie on the same copy of a chromosome?
biotoolx samtools phase data/human1.bam 2> /dev/null | sort > out/phase.txt
grep "^PS" out/phase.txt | head -5

# Which stretches did a targeted experiment reach?
biotoolx samtools targetcut data/HG00349.bam 2> /dev/null | cut -f 1-6 > out/targets.txt
head -3 out/targets.txt

# What if the genome was written with gaps?
printf '>copy\nACGTAC**GTACGTTGCA\n' > out/padded.fa
printf '@SQ\tSN:copy\tLN:18\nr1\t0\tcopy\t1\t60\t6M2D4M\t*\t0\t0\tACGTACGTAC\t*\nr2\t0\tcopy\t9\t60\t10M\t*\t0\t0\tGTACGTTGCA\t*\n' > out/padded.sam
biotoolx samtools depad --no-PG -s -T out/padded.fa -o out/usual.sam out/padded.sam
cat out/usual.sam

# The numbers that the page compares.
{
  echo question,value
  echo "clipped,$(awk '/TOTAL CLIPPED/ { print $3 }' out/clipped.txt)"
  echo "not_clipped,$(awk '/^NOT CLIPPED/ { print $3 }' out/clipped.txt)"
  echo "amplicons,$(grep '^SS.Number of amplicons' out/amplicons.txt | cut -f 4)"
  echo "consensus_a,$(grep -v '>' out/consensus.fa | tr -cd A | wc -c | tr -d ' ')"
  echo "consensus_n,$(grep -v '>' out/consensus.fa | tr -cd N | wc -c | tr -d ' ')"
  echo "genome_a,$(grep -v '>' out/reference.fa | tr -cd A | wc -c | tr -d ' ')"
  echo "phase_set_start,$(grep '^PS' out/phase.txt | head -1 | cut -f 3)"
  echo "targets,$(wc -l < out/targets.txt | tr -d ' ')"
  echo "second_read_starts_at,$(grep '^r2' out/usual.sam | cut -f 4)"
} > answers.csv
cat answers.csv
