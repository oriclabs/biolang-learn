# Do the genotypes give the published frequencies? With BioToolX.
region=22:36000000-37000000
groups="AFR AMR EAS EUR SAS"
mkdir -p out

# Who are the 2,504 people?
for g in $groups; do
  awk -v g=$g 'NR > 1 && $3 == g { print $1 }' data/people.panel > out/$g.txt
  echo "$g: $(grep -c . out/$g.txt) people"
done

# Do the genotypes give the published frequencies?
echo "group,variants,same,present" > answers.csv
echo "group,computed,published" > apol1.csv
for g in $groups; do
  biotoolx bcftools view -r $region -S out/$g.txt -O b -o out/$g.bcf data/chr22.vcf.gz
  biotoolx bcftools query -f "%POS\t%AC\t%AN\t%${g}_AF\n" out/$g.bcf | awk -v g=$g '
    {
      n = split($2, count, ","); split($4, published, ","); good = 1; seen = 0
      for (i = 1; i <= n; i++) {
        ours = count[i] / $3; apart = ours - published[i]; if (apart < 0) apart = -apart
        if (apart >= 0.0000501) good = 0
        if (count[i] > 0) seen = 1
        if ($1 == 36661906 && i == 1) printf "%s,%.4f,%s\n", g, ours, published[1] >> "apol1.csv"
      }
      all++; same += good; present += seen
    }
    END { print g "," all "," same "," present >> "answers.csv" }'
done
cat answers.csv

# Where does one variant of a gene occur?
cat apol1.csv

# Which group has the most variants?
sort -t , -k 4,4nr answers.csv | head -n 1
