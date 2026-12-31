# Look into a VCF file, with BioToolX.
set -e
export LC_ALL=C
mkdir -p out

# What is in a VCF file?
biotoolx bcftools head -s 1 data/people.vcf.gz | tail -4 | cut -c1-150 > out/head.txt
cat out/head.txt
biotoolx bcftools query -l data/people.vcf.gz > out/people.txt
wc -l < out/people.txt

# How is one place found in a large file?
cp data/people.vcf.gz out/people.vcf.gz
biotoolx bcftools index -f -t out/people.vcf.gz
biotoolx bcftools index -s out/people.vcf.gz > out/index.txt
cat out/index.txt
biotoolx tabix out/people.vcf.gz chr22:16570000-16575000 | cut -f 1-5 > out/place.txt
head -3 out/place.txt

# Which variants are common?
biotoolx bcftools view --no-version -H -G -i 'AF >= 0.05 && TYPE = "snp"' out/people.vcf.gz > out/common.vcf
wc -l < out/common.vcf

# Who carries a variant?
biotoolx bcftools query -i 'GT = "alt"' -f '[%CHROM:%POS %REF>%ALT %SAMPLE %GT\n]' out/people.vcf.gz > out/carriers.txt
head -3 out/carriers.txt
wc -l < out/carriers.txt

# How do the numbers look for a few people?
biotoolx bcftools view --no-version -s HG00096,HG00097,HG00099 -c 1 out/people.vcf.gz -o out/three.vcf
biotoolx bcftools stats -s - out/three.vcf | grep -v "^#" > out/stats.txt
grep "^SN\|^TSTV\|^PSC" out/stats.txt

# What if the lines are out of order?
{ grep "^#" out/three.vcf; grep -v "^#" out/three.vcf | sort -k5,5 -k2,2n; } > out/mixed.vcf
biotoolx bcftools sort out/mixed.vcf -o out/sorted.vcf 2> /dev/null
biotoolx bcftools query -f '%POS\n' out/sorted.vcf | sort -n -c && echo "in order"

# The numbers that the page compares.
{
  echo question,value
  echo "people,$(wc -l < out/people.txt | tr -d ' ')"
  echo "variants,$(cut -f 3 out/index.txt)"
  echo "in_region,$(wc -l < out/place.txt | tr -d ' ')"
  echo "common_snps,$(wc -l < out/common.vcf | tr -d ' ')"
  echo "genotypes_with_a_variant,$(wc -l < out/carriers.txt | tr -d ' ')"
  echo "variants_in_three_people,$(grep -vc '^#' out/three.vcf)"
  echo "transitions,$(grep '^TSTV' out/stats.txt | cut -f 3)"
  echo "transversions,$(grep '^TSTV' out/stats.txt | cut -f 4)"
  echo "first_after_sorting,$(grep -v '^#' out/sorted.vcf | head -1 | cut -f 2)"
} > answers.csv
cat answers.csv
