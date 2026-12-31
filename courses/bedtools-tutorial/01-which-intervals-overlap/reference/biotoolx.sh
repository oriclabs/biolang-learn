# Overlaps between intervals, with BioToolX
set -eu
mkdir -p out

# Which parts of the CpG islands lie in exons?
biotoolx bedtools intersect -a data/cpg.bed -b data/exons.bed > out/parts.bed
head -5 out/parts.bed

# Which exon does each island meet?
biotoolx bedtools intersect -a data/cpg.bed -b data/exons.bed -wa -wb > out/pairs.bed
head -5 out/pairs.bed

# How many bases do they share?
biotoolx bedtools intersect -a data/cpg.bed -b data/exons.bed -wo > out/shared.bed
head -10 out/shared.bed

# How many exons does each island meet?
biotoolx bedtools intersect -a data/cpg.bed -b data/exons.bed -c > out/counts.bed
head -10 out/counts.bed

# Which islands meet no exon?
biotoolx bedtools intersect -a data/cpg.bed -b data/exons.bed -v > out/none.bed
head -10 out/none.bed

# Which exons cover at least half of an island?
biotoolx bedtools intersect -a data/cpg.bed -b data/exons.bed -wo -f 0.50 > out/half.bed
head -10 out/half.bed

# What changes when the files are sorted?
biotoolx bedtools intersect -a data/gwas.bed -b data/hesc.chromHmm.bed -sorted > out/states.bed
wc -l < out/states.bed

# What do several files say at once?
biotoolx bedtools intersect -a data/exons.bed -b data/cpg.bed data/gwas.bed data/hesc.chromHmm.bed -sorted -wa -wb -names cpg gwas chromhmm > out/three.bed
head -10000 out/three.bed | tail -10

# The counts of each result, which the page compares.
told() { awk -F'\t' -v question="$1" "{ lines++; bases += $2 } END { print question \",\" lines+0 \",\" bases+0 }" "$3"; }
{
  echo question,lines,bases
  told parts '$3 - $2' out/parts.bed
  awk '$5 > 0' out/counts.bed > out/some.bed
  told with_exon '$3 - $2' out/some.bed
  told without_exon '$3 - $2' out/none.bed
  told half '$NF' out/half.bed
  told snps_in_states '$3 - $2' out/states.bed
  for name in cpg gwas chromhmm; do
    awk -F'\t' -v name="$name" '$7 == name { from = $2 > $9 ? $2 : $9; to = $3 < $10 ? $3 : $10; print $1 "\t" from "\t" to }' out/three.bed > out/one.bed
    told "exons_$name" '$3 - $2' out/one.bed
  done
} > overlaps.csv
cat overlaps.csv
