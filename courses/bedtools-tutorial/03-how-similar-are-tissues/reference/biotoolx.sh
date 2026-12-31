#!/bin/sh
# How similar are the open regions of twenty fetal tissues? With BioToolX.
set -e
mkdir -p out

# How similar are two samples of the heart?
biotoolx bedtools jaccard -a data/fHeart-DS16621.bed -b data/fHeart-DS15839.bed > out/hearts.txt
cat out/hearts.txt

# How similar are heart and skin?
biotoolx bedtools jaccard -a data/fHeart-DS16621.bed -b data/fSkin_fibro_bicep_R-DS19745.bed > out/heart-skin.txt
cat out/heart-skin.txt

# How similar is every pair of the twenty samples?
for a in data/f*.bed; do
  for b in data/f*.bed; do
    score=$(biotoolx bedtools jaccard -a "$a" -b "$b" | awk 'NR > 1 { print $3 }')
    printf '%s\t%s\t%s\n' "$(basename "$a" .bed)" "$(basename "$b" .bed)" "$score"
  done
done > out/pairwise.txt
head -5 out/pairwise.txt
awk -F'\t' '
  !($2 in seen) { seen[$2] = 1; names[++n] = $2 }
  { score[$1, $2] = $3 }
  END {
    printf "sample"; for (j = 1; j <= n; j++) printf ",%s", names[j]; print ""
    for (i = 1; i <= n; i++) { printf "%s", names[i]; for (j = 1; j <= n; j++) printf ",%s", score[names[i], names[j]]; print "" }
  }' out/pairwise.txt > similarity.csv

# Do samples of the same tissue lie together?
# The tutorial goes on in R from here, with the table above.

# Which tissues are alike?
# As above: the heatmap is drawn in R.
