# How many variants does a benchmark hold? With BioToolX.
# What is in the file?
biotoolx bcftools view -H data/hg001.vcf.gz | head -n 3 | cut -f 1-5

# How many variants of each kind are there?
biotoolx bcftools query -f '%REF\t[%TGT]\n' data/hg001.vcf.gz | awk -F'\t' '
  # What changed, once the letters that both share at the ends are gone
  function change(r, a,    x, y, s, t, h) {
    x = length(r); y = length(a); s = x < y ? x : y
    while (t < s && substr(r, x - t, 1) == substr(a, y - t, 1)) t++
    while (h < s - t && substr(r, h + 1, 1) == substr(a, h + 1, 1)) h++
    gone = x - h - t; made = y - h - t
  }
  { seen[$0]++ }
  END {
    for (k in seen) {
      times = seen[k]; split(k, part, "\t"); split(part[2], a, "[|/]"); all += times
      if (index(part[2], "|")) phased += times
      other = ins = del = both = 0
      for (i = 1; i <= 2; i++) if (a[i] != part[1]) {
        change(part[1], a[i])
        if (gone == made) continue
        other++; if (!gone) ins++; else if (!made) del++; else both++
        size = made - gone; if (other == 1) first = size
      }
      if (!other) {
        snp += times; if (a[1] == a[2]) equal += times; else different += times
        for (i = 1; i <= 2; i++) if (a[i] != part[1]) if (index("AGA CTC", part[1] a[i])) ts += times; else tv += times
      } else if (ins == other) { inserted += times; long[first] += times }
      else if (del == other) { deleted += times; long[first] += times }
      else mixed += times
    }
    print "question,value" > "answers.csv"
    print "variants," all "\nsingle bases," snp "\ninsertions," inserted "\ndeletions," deleted "\nmixed," mixed > "answers.csv"
    print "single bases with different copies," different "\nsingle bases with equal copies," equal > "answers.csv"
    print "transitions," ts "\ntransversions," tv "\nphased genotypes," phased > "answers.csv"
    print "length,variants" > "lengths.csv"
    for (k = -12; k <= 12; k++) if (k) print k "," long[k] + 0 > "lengths.csv"
    printf "%.1f %% of them are one base long\n", 100 * (long[1] + long[-1]) / (inserted + deleted) > "one.txt"
  }'
cat answers.csv

# How long are the insertions and deletions?
cat lengths.csv one.txt
