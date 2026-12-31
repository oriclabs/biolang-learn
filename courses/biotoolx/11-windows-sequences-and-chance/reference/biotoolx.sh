# Windows, sequences and chance, with BioToolX.
set -e
export LC_ALL=C
mkdir -p out

# How many exons lie in each window?
printf 'chr22\t40001\n' > out/chr22.sizes
awk -F'\t' 'BEGIN { OFS = "\t" } $3 == "exon" { split($9, a, "\""); print $1, $4 - 1, $5, a[2], 0, $7 }' data/chr22.gtf | biotoolx bedtools sort -i - > out/exons.bed
biotoolx bedtools makewindows -g out/chr22.sizes -w 10000 > out/windows.bed
biotoolx bedtools annotate -i out/windows.bed -files out/exons.bed -counts > out/annotated.bed
cat out/annotated.bed
biotoolx bedtools summary -i out/exons.bed -g out/chr22.sizes > out/summary.txt
cat out/summary.txt

# How rich in G and C is each window?
biotoolx bedtools nuc -fi data/chr22.fa -bed out/windows.bed > out/nuc.txt
cut -f 1-5 out/nuc.txt

# What is the sequence of an exon?
biotoolx bedtools getfasta -fi data/chr22.fa -bed out/exons.bed -s -name -fo out/exons.fa
head -2 out/exons.fa
biotoolx bedtools maskfasta -fi data/chr22.fa -bed out/exons.bed -fo out/masked.fa
grep -v ">" out/masked.fa | tr -cd N | wc -c

# How many bases of exon does each gene have?
biotoolx bedtools groupby -i out/exons.bed -g 4 -c 2,3,1 -o min,max,count > out/genes.txt
cat out/genes.txt
biotoolx bedtools groupby -i out/exons.bed -g 4 -c 2 -o collapse | biotoolx bedtools expand -c 2 > out/expanded.txt
head -3 out/expanded.txt

# How far apart are the exons?
biotoolx bedtools spacing -i out/exons.bed > out/spacing.txt
head -3 out/spacing.txt

# Do two sets meet more often than by chance?
biotoolx bcftools query -f '%CHROM\t%POS0\t%END\t%ID\n' data/gnomad.vcf.gz | sort -k1,1 -k2,2n -k3,3n -k4,4 -u > out/variants.bed
biotoolx bedtools merge -i out/exons.bed > out/merged.bed
biotoolx bedtools fisher -a out/variants.bed -b out/merged.bed -g out/chr22.sizes > out/fisher.txt
cat out/fisher.txt
biotoolx bedtools reldist -a out/variants.bed -b out/merged.bed > out/reldist.txt
head -4 out/reldist.txt

# What does chance look like?
biotoolx bedtools shuffle -i out/exons.bed -g out/chr22.sizes -seed 42 > out/shuffled.bed
head -3 out/shuffled.bed
biotoolx bedtools random -g out/chr22.sizes -l 100 -n 5 -seed 42 > out/random.bed
cat out/random.bed
biotoolx bedtools sample -i out/variants.bed -n 5 -seed 42 > out/sample.bed
cat out/sample.bed

# How is work shared out?
biotoolx bedtools split -i out/variants.bed -n 3 -p out/share -a simple > out/split.txt
cat out/split.txt

# The numbers that the page compares.
{
  echo question,value
  echo "exons_in_the_first_window,$(awk '$2 == 0' out/annotated.bed | cut -f 4)"
  echo "exons,$(wc -l < out/exons.bed | tr -d ' ')"
  echo "g_and_c_in_the_first_window,$(sed -n 2p out/nuc.txt | awk '{ printf "%.4f", $5 }')"
  echo "bases_in_exons,$(awk '{ n += $3 - $2 } END { print n }' out/merged.bed)"
  echo "exons_of_the_first_gene,$(head -1 out/genes.txt | cut -f 4)"
  echo "first_gap,$(sed -n 2p out/spacing.txt | cut -f 7)"
  echo "variants_in_exons,$(awk '/Number of overlaps/ { print $5 }' out/fisher.txt)"
  echo "variants,$(wc -l < out/variants.bed | tr -d ' ')"
} > answers.csv
cat answers.csv
