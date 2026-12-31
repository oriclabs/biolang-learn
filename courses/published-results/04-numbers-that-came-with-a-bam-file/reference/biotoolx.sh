# Are the numbers that came with a BAM file right? With BioToolX.
mkdir -p out

# What did the project write down?
# Prints the value of one column of the project's table
said() { awk -F'\t' -v name="$1" 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == name) k = i } NR == 2 { print $k }' data/reads.bas; }
echo "$(said sample): $(said '#_total_reads') reads, $(said '#_total_bases') bases"

# Do the reads give the same numbers?
biotoolx samtools stats data/reads.bam > out/stats.txt
# Prints one number of the summary
summary() { awk -F'\t' -v name="$1:" '$1 == "SN" && $2 == name { print $3 }' out/stats.txt; }
biotoolx samtools index -o out/reads.bam.bai data/reads.bam
printf '20\t0\t63025520\n' > out/chr20.bed
on_genome=$(biotoolx samtools bedcov -j -g 0x700 -X out/chr20.bed data/reads.bam out/reads.bam.bai | cut -f 4)
{
  echo "question,published,computed"
  echo "reads,$(said '#_total_reads'),$(summary 'raw total sequences')"
  echo "mapped reads,$(said '#_mapped_reads'),$(summary 'reads mapped')"
  echo "mapped reads from pairs,$(said '#_mapped_reads_paired_in_sequencing'),$(biotoolx samtools view -c -f 1 -F 4 data/reads.bam)"
  echo "properly paired reads,$(said '#_mapped_reads_properly_paired'),$(summary 'reads properly paired')"
  echo "duplicate reads,$(said '#_duplicate_reads'),$(summary 'reads duplicated')"
  echo "bases,$(said '#_total_bases'),$(summary 'total length')"
  echo "bases of duplicate reads,$(said '#_duplicate_bases'),$(summary 'bases duplicated')"
  echo "mapped bases,$(said '#_mapped_bases'),$on_genome"
} > answers.csv
cat answers.csv

# What is a mapped base?
{
  echo "meaning,bases"
  echo "all bases of mapped reads,$(summary 'bases mapped')"
  echo "bases that the aligner used,$(summary 'bases mapped (cigar)')"
  echo "bases on a base of the genome,$on_genome"
} > mapped.csv
cat mapped.csv

# How long were the pieces of DNA?
median=$(awk -F'\t' '$1 == "IS" { size[++n] = $2; pairs[n] = $3; total += $3 } END { for (i = 1; i <= n; i++) { if (seen * 2 < total) m = size[i]; seen += pairs[i] } print m }' out/stats.txt)
echo "Half of the pieces are $median bases long or shorter; the project gives $(said median_insert_size)."
echo "The mean is $(summary 'insert size average'); the project gives $(said mean_insert_size)."
