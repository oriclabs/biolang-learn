# Genes, reads and variants on one map, with BioToolX.
set -e
export LC_ALL=C
mkdir -p out

# Which gene is nearest?
awk -F'\t' 'BEGIN { OFS = "\t" } $3 == "transcript" { split($9, a, "\""); print $1, $4 - 1, $5, a[2], ".", $7 }' data/chr22.gtf | biotoolx bedtools sort -i - > out/genes.bed
biotoolx bcftools query -f '%CHROM\t%POS0\t%END\t%ID\n' data/gnomad.vcf.gz | sort -k1,1 -k2,2n -k3,3n -k4,4 -u > out/variants.bed
biotoolx bedtools closest -a out/variants.bed -b out/genes.bed -d > out/closest.bed
cut -f 1-4,8,11 out/closest.bed | head -3

# What lies within 500 bases?
biotoolx bedtools window -a out/genes.bed -b out/variants.bed -w 500 -c > out/window.bed
head -3 out/window.bed

# How much of each gene do the reads cover?
biotoolx bedtools coverage -a out/genes.bed -b data/human1.bam > out/coverage.bed
head -3 out/coverage.bed

# What is the mean quality of the variants in each gene?
biotoolx bcftools query -f '%CHROM\t%POS0\t%END\t%ID\t%QUAL\n' data/gnomad.vcf.gz | sort -k1,1 -k2,2n -k3,3n -k4,4 -k5,5 > out/scored.bed
biotoolx bedtools map -a out/genes.bed -b out/scored.bed -c 5,5 -o count,mean > out/map.bed
head -3 out/map.bed

# Which part of the genes is not in an exon?
awk -F'\t' 'BEGIN { OFS = "\t" } $3 == "exon" { print $1, $4 - 1, $5 }' data/chr22.gtf | biotoolx bedtools sort -i - > out/exons.bed
biotoolx bedtools subtract -a out/genes.bed -b out/exons.bed > out/introns.bed
head -3 out/introns.bed

# What lies around a gene?
printf 'chr22\t40001\n' > out/chr22.sizes
biotoolx bedtools slop -i out/genes.bed -g out/chr22.sizes -b 100 > out/wider.bed
biotoolx bedtools flank -i out/genes.bed -g out/chr22.sizes -l 1000 -r 0 -s > out/upstream.bed
biotoolx bedtools shift -i out/genes.bed -g out/chr22.sizes -s 50 > out/shifted.bed
head -2 out/wider.bed out/upstream.bed out/shifted.bed

# Which genes form a group?
biotoolx bedtools cluster -i out/genes.bed -d 1000 > out/clusters.bed
cut -f 1-4,7 out/clusters.bed | head -4

# Where do several samples have reads?
for n in 1 2; do biotoolx bedtools genomecov -ibam data/human$n.bam -bg > out/human$n.bedgraph; biotoolx bedtools merge -i out/human$n.bedgraph > out/human$n.bed; done
biotoolx bedtools multiinter -header -names one two -i out/human1.bed out/human2.bed > out/several.bed
head -4 out/several.bed
biotoolx bedtools unionbedg -header -names one two -i out/human1.bedgraph out/human2.bedgraph > out/depths.bed
head -4 out/depths.bed

# The numbers that the page compares.
{
  echo question,value
  echo "variants_in_a_gene,$(awk '$NF == 0' out/closest.bed | cut -f 1-4 | sort -u | wc -l | tr -d ' ')"
  echo "near_the_first_gene,$(head -1 out/window.bed | cut -f 7)"
  echo "reads_on_the_first_gene,$(head -1 out/coverage.bed | cut -f 7)"
  echo "bases_with_reads,$(head -1 out/coverage.bed | cut -f 8)"
  echo "mean_quality,$(head -1 out/map.bed | awk '{ printf "%.3f", $8 }')"
  echo "bases_outside_exons,$(awk '{ n += $3 - $2 } END { print n }' out/introns.bed)"
  echo "start_before_the_second_gene,$(head -1 out/upstream.bed | cut -f 2)"
  echo "groups,$(cut -f 7 out/clusters.bed | sort -u | wc -l | tr -d ' ')"
  echo "bases_in_both,$(awk '$4 == 2 { n += $3 - $2 } END { print n }' out/several.bed)"
} > answers.csv
cat answers.csv
