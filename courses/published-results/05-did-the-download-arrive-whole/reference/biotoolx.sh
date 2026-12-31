# Did the download arrive whole? With BioToolX.
mkdir -p out

# What does the archive say?
# Prints the value of one column of the archive's table
said() { awk -F'\t' -v name="$1" 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == name) k = i } NR == 2 { print $k }' data/archive.tsv; }
echo "$(said run_accession): $(said read_count) pairs of reads, $(said base_count) bases"

# Is every file complete?
# Compares a file with a size and a checksum
whole() {
  size=wrong; sum=wrong
  if [ "$(wc -c < "$1" | tr -d ' ')" = "$2" ]; then size=right; fi
  if [ "$(md5sum < "$1" | cut -c 1-32)" = "$3" ]; then sum=right; fi
  echo "$1: size $size, checksum $sum"
}
for i in 1 2; do
  whole data/reads_$i.fastq.gz "$(said fastq_bytes | cut -d ';' -f $i)" "$(said fastq_md5 | cut -d ';' -f $i)"
done

# Do the reads add up?
biotoolx samtools import -1 data/reads_1.fastq.gz -2 data/reads_2.fastq.gz -u -o out/run.bam
biotoolx samtools stats out/run.bam > out/stats.txt
# Prints one number of the summary
summary() { awk -F'\t' -v name="$1:" '$1 == "SN" && $2 == name { print $3 }' out/stats.txt; }
{
  echo "question,published,computed"
  echo "pairs of reads,$(said read_count),$(summary '1st fragments')"
  echo "second reads,$(said read_count),$(summary 'last fragments')"
  echo "bases,$(said base_count),$(summary 'total length')"
} > answers.csv
cat answers.csv

# How long are the reads?
awk -F'\t' 'BEGIN { print "length,reads" } $1 == "RL" { print $2 "," $3 }' out/stats.txt > lengths.csv
head -n 4 lengths.csv
