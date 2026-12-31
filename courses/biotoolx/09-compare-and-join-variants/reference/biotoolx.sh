# Compare and join files of variants, with BioToolX.
set -e
export LC_ALL=C
mkdir -p out

# Do two files mean the same variant?
biotoolx bcftools norm --no-version -f data/chr22.fa -m -any data/dbsnp.vcf.gz -o out/normal.vcf 2>&1 | grep Lines > out/norm.txt
cat out/norm.txt

# Which variants pass?
biotoolx bcftools filter --no-version -s LOWQUAL -e 'QUAL < 1000' data/gnomad.vcf.gz -o out/marked.vcf
biotoolx bcftools query -f '%FILTER\n' out/marked.vcf | sort | uniq -c

# What is a variant called in dbSNP?
for f in dbsnp gnomad; do cp data/$f.vcf.gz out/; biotoolx bcftools index -f -t out/$f.vcf.gz; done
biotoolx bcftools annotate --no-version -x ID -O z -o out/bare.vcf.gz out/gnomad.vcf.gz
biotoolx bcftools index -f -t out/bare.vcf.gz
biotoolx bcftools view --no-version -O z -o out/normal.vcf.gz out/normal.vcf
biotoolx bcftools index -f -t out/normal.vcf.gz
biotoolx bcftools annotate --no-version -a out/normal.vcf.gz -c ID out/bare.vcf.gz | biotoolx bcftools sort -o out/annotated.vcf - 2> /dev/null
biotoolx bcftools view --no-version -H -i 'ID != "."' out/annotated.vcf > out/named.txt
wc -l < out/named.txt

# Which variants do two files share?
biotoolx bcftools isec --no-version -p out/isec out/gnomad.vcf.gz out/dbsnp.vcf.gz
wc -l < out/isec/sites.txt
biotoolx bcftools isec -n =2 -c none out/gnomad.vcf.gz out/dbsnp.vcf.gz > out/shared.txt
wc -l < out/shared.txt

# How are two samples put together?
for n in 1 2; do biotoolx bcftools norm --no-version -m +any data/human$n.g.vcf.gz -O z -o out/h$n.vcf.gz 2> /dev/null; biotoolx bcftools index -f -t out/h$n.vcf.gz; done
biotoolx bcftools merge --no-version out/h1.vcf.gz out/h2.vcf.gz -o out/merged.vcf
biotoolx bcftools query -l out/merged.vcf
grep -vc "^#" out/merged.vcf

# How are the parts of one file joined?
biotoolx bcftools view --no-version -r chr22:1-20000 --regions-overlap 0 out/gnomad.vcf.gz -o out/part1.vcf
biotoolx bcftools view --no-version -r chr22:20001-40001 --regions-overlap 0 out/gnomad.vcf.gz -o out/part2.vcf
biotoolx bcftools concat --no-version out/part1.vcf out/part2.vcf -o out/joined.vcf 2> /dev/null
grep -vc "^#" out/joined.vcf

# How is a sample given another name?
biotoolx bcftools query -l data/virus1.vcf.gz
echo "patient1" > out/name.txt
biotoolx bcftools reheader -s out/name.txt data/virus1.vcf.gz -o out/renamed.vcf.gz
biotoolx bcftools query -l out/renamed.vcf.gz

# How do the variants look in another program's format?
biotoolx bcftools view --no-version -s HG00096,HG00097 -O z -o out/two.vcf.gz data/people.vcf.gz
biotoolx bcftools convert --hapsample out/haps out/two.vcf.gz 2> /dev/null
gunzip -c out/haps.hap.gz > out/haps.txt
head -2 out/haps.txt

# Which sequence does the sample have?
biotoolx bcftools index -f -t out/renamed.vcf.gz
biotoolx bcftools consensus -f data/virus.fa out/renamed.vcf.gz 2> /dev/null > out/patient.fa
head -c 200 out/patient.fa

# The numbers that the page compares.
{
  echo question,value
  echo "variants_split,$(cut -d : -f 2 out/norm.txt | tr -d '\t' | cut -d / -f 2)"
  echo "lines_after_norm,$(grep -vc '^#' out/normal.vcf)"
  echo "passed,$(grep -v '^#' out/marked.vcf | cut -f 7 | grep -cx PASS)"
  echo "low_quality,$(grep -v '^#' out/marked.vcf | cut -f 7 | grep -cx LOWQUAL)"
  echo "named_after_dbsnp,$(wc -l < out/named.txt | tr -d ' ')"
  echo "shared_with_same_alleles,$(wc -l < out/shared.txt | tr -d ' ')"
  echo "two_samples_together,$(grep -vc '^#' out/merged.vcf)"
  echo "parts_joined,$(grep -vc '^#' out/joined.vcf)"
  echo "sequence_length,$(grep -v '>' out/patient.fa | tr -d '\n' | wc -c | tr -d ' ')"
} > answers.csv
cat answers.csv
