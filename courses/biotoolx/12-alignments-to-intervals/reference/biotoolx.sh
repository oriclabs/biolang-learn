# From alignments to intervals and back, with BioToolX.
set -e
export LC_ALL=C
mkdir -p out

# How do alignments become intervals?
biotoolx bedtools bamtobed -i data/human1.bam > out/reads.bed
head -3 out/reads.bed
biotoolx samtools sort -n --no-PG -o out/names.bam data/human1.bam
biotoolx bedtools bamtobed -bedpe -i out/names.bam 2> /dev/null > out/pairs.bedpe
head -2 out/pairs.bedpe

# And intervals alignments?
printf 'chr22\t40001\n' > out/chr22.sizes
biotoolx bedtools bedtobam -i data/chr22.bed12 -g out/chr22.sizes -bed12 | biotoolx samtools view > out/genes.sam
head -2 out/genes.sam
biotoolx bedtools bedpetobam -i out/pairs.bedpe -g out/chr22.sizes 2> /dev/null | biotoolx samtools view | head -20 > out/pairs.sam
head -2 out/pairs.sam

# How do the reads get back into FASTQ files?
biotoolx bedtools bamtofastq -i out/names.bam -fq out/one.fastq -fq2 out/two.fastq 2> /dev/null
head -4 out/one.fastq

# What are the parts of a gene with several exons?
biotoolx bedtools bed12tobed6 -i data/chr22.bed12 > out/exons.bed
head -5 out/exons.bed

# Which pairs meet a gene?
cut -f 1-4 data/chr22.bed12 > out/genes.bed
biotoolx bedtools pairtobed -a out/pairs.bedpe -b out/genes.bed -type both > out/in-genes.bedpe
wc -l < out/in-genes.bedpe
biotoolx samtools sort -n --no-PG -o out/names2.bam data/human2.bam
biotoolx bedtools bamtobed -bedpe -i out/names2.bam 2> /dev/null | grep -v '^\.' > out/pairs2.bedpe
grep -v '^\.' out/pairs.bedpe | head -50 > out/pairs1.bedpe
biotoolx bedtools pairtopair -a out/pairs1.bedpe -b out/pairs2.bedpe -type both > out/shared.bedpe
wc -l < out/shared.bedpe
biotoolx bedtools window -a out/genes.bed -b out/exons.bed -w 0 | biotoolx bedtools overlap -i stdin -cols 2,3,6,7 > out/overlap.txt
head -3 out/overlap.txt

# How many reads of each sample lie on each gene?
for n in 1 2; do cp data/human$n.bam out/; biotoolx samtools index out/human$n.bam; done
biotoolx bedtools multicov -bams out/human1.bam out/human2.bam -bed out/genes.bed > out/counts.txt
cat out/counts.txt
biotoolx bedtools tag -i data/human1.bam -files out/genes.bed -names | biotoolx samtools view > out/tagged.sam
grep -c "YB:Z" out/tagged.sam

# How do I look at the places?
biotoolx bedtools links -i out/genes.bed -org human -db hg38 > out/links.html
grep -c "<a href" out/links.html
biotoolx bedtools igv -i out/genes.bed -path pictures -name > out/igv.txt
head -6 out/igv.txt

# The numbers that the page compares.
{
  echo question,value
  echo "intervals,$(wc -l < out/reads.bed | tr -d ' ')"
  echo "genes,$(wc -l < out/genes.sam | tr -d ' ')"
  echo "first_of_a_pair,$(awk 'END { print NR / 4 }' out/one.fastq)"
  echo "exons,$(wc -l < out/exons.bed | tr -d ' ')"
  echo "sample_1_on_the_first_gene,$(head -1 out/counts.txt | cut -f 5)"
  echo "sample_2_on_the_first_gene,$(head -1 out/counts.txt | cut -f 6)"
  echo "reads_on_any_gene,$(grep -c 'YB:Z' out/tagged.sam)"
} > answers.csv
cat answers.csv
