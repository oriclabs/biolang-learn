# Charts from your files, with BioToolX.
set -e
export LC_ALL=C
mkdir -p out

# What does a chart need?
printf 'chr20\t1400000\t1500000\n' > out/window.bed
biotoolx samtools depth -a -b out/window.bed data/HG00349.bam > out/depth.txt
biotoolx plot depth out/depth.txt title="Reads on chromosome 20" -o depth.svg
awk '{ n += $3 } END { print NR, n / NR }' out/depth.txt

# How far apart are the two ends of a pair?
biotoolx samtools stats data/HG00349.bam | grep -v "^#" > out/stats.txt
biotoolx plot insert-sizes out/stats.txt title="Length of the fragments" -o sizes.svg
grep "insert size average" out/stats.txt | cut -f 2-3

# How do I draw a table of my own?
printf 'person\tdepth\n' > out/people.tsv
for p in HG00349 HG00350 HG00351 HG00358; do biotoolx samtools depth -a -b out/window.bed data/$p.bam | awk -v p=$p '{ n += $3 } END { printf "%s\t%.2f\n", p, n / NR }' >> out/people.tsv; done
biotoolx plot bar out/people.tsv label=person value=depth title="Mean depth" -o people.svg
cat out/people.tsv

# How do I change how it looks?
biotoolx plot bar out/people.tsv label=person value=depth theme=ggplot -o out/ggplot.png
biotoolx plot help bar | head -20

# How do several charts go into one figure?
biotoolx plot figure depth:out/depth.txt insert-sizes:out/stats.txt columns=2 -o out/figure.svg
ls out

# The numbers that the page compares.
{
  echo question,value
  echo "places,$(wc -l < out/depth.txt | tr -d ' ')"
  echo "mean_length,$(grep 'insert size average' out/stats.txt | cut -f 3)"
  tail -n +2 out/people.tsv | tr '\t' ','
} > answers.csv
cat answers.csv
