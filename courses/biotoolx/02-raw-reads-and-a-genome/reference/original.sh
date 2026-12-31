# Raw reads and a genome, with the original programs.
set -e
export LC_ALL=C
mkdir -p out

# Are the reads good?
fastqc -q -o out data/reads_1.fastq.gz data/reads_2.fastq.gz > /dev/null
unzip -p out/reads_1_fastqc.zip reads_1_fastqc/fastqc_data.txt | tail -n +2 > out/quality.txt
grep ">>" out/quality.txt | grep -v END

# How do the pairs go into one file?
samtools import -1 data/reads_1.fastq.gz -2 data/reads_2.fastq.gz -R sample1 --no-PG -O sam -o out/reads.sam
head -4 out/reads.sam

# How do they come back out?
samtools fastq -n -1 out/again_1.fastq -2 out/again_2.fastq out/reads.sam
gunzip -c data/reads_1.fastq.gz | awk 'NR % 2 == 0' > out/before.txt
awk 'NR % 2 == 0' out/again_1.fastq > out/after.txt
cmp out/before.txt out/after.txt && echo "the same bases and qualities"
samtools fasta out/reads.sam > out/reads.fa
head -4 out/reads.fa

# How is a genome packed so that a part can be read alone?
bgzip -c data/virus.fa > out/virus.fa.gz
samtools faidx out/virus.fa.gz
cat out/virus.fa.gz.fai
samtools faidx out/virus.fa.gz MT192765.1:21552-21611 > out/spike.fa
cat out/spike.fa

# Can one read be found without reading them all?
gunzip -c data/reads_1.fastq.gz > out/reads_1.fastq
samtools fqidx out/reads_1.fastq
samtools fqidx out/reads_1.fastq "$(awk 'NR == 5 { print $1 }' out/reads_1.fastq.fai)" > out/one.fastq
cat out/one.fastq

# What does a header need to know of the genome?
samtools dict -a MT192765.1 -s "SARS-CoV-2" -u virus.fa data/virus.fa > out/virus.dict
cat out/virus.dict

# The numbers that the page compares.
{
  echo question,value
  echo "reads,$(grep -vc '^@' out/reads.sam)"
  echo "bases_read_1,$(awk '{ n += length($0) } NR % 2 { b += length($0) } END { print b }' out/after.txt)"
  echo "genome_length,$(cut -f 2 out/virus.fa.gz.fai)"
  echo "spike_g_and_c,$(grep -v '>' out/spike.fa | tr -cd GC | wc -c | tr -d ' ')"
  echo "length_of_read_5,$(sed -n 2p out/one.fastq | tr -d '\n' | wc -c | tr -d ' ')"
} > answers.csv
cat answers.csv
