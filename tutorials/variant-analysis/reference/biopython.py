# The variants tutorial with pandas, as Biopython does not read VCF files: the
# expected output. https://biolang.dev/docs/tutorials/variant-analysis.html
import pandas as pd

TRANSITIONS = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}


# Every new base of every place that has one: A>C,G is two.
def snps(table):
    return [(r.REF, alt) for r in table.itertuples() for alt in r.ALT.split(",") if len(r.REF) == len(alt) == 1]


def counts(column):
    return ", ".join(f"{key} {n}" for key, n in column.value_counts(sort=False).sort_values(ascending=False, kind="stable").items())


# Step 1: read the file
with open("data/patient.vcf") as handle:
    skip = sum(line.startswith("##") for line in handle)
variants = pd.read_csv("data/patient.vcf", sep="\t", skiprows=skip).rename(columns={"#CHROM": "CHROM"})
first = variants.iloc[0]
print(f"variants {len(variants)}")
print(f"first {first['CHROM']}:{first['POS']} {first['REF']}>{first['ALT']}")
print(f"quality {first['QUAL']:.0f} genotype {first['patient1']}")

# Step 2: what kinds are there?
alleles = variants["ALT"].str.split(",")
print(f"SNPs {len(snps(variants))} indels {alleles.str.len().sum() - len(snps(variants))}")
print(f"places with two new alleles {(alleles.str.len() == 2).sum()}")

# Step 3: keep the calls you can trust
passed = variants[variants["FILTER"] == "PASS"]
good = passed[passed["QUAL"] >= 30]
print(f"passed {len(passed)}")
print(f"quality 30 or more {len(good)}")

# Step 4: how many reads are behind each one?
good = good.assign(depth=good["INFO"].str.extract(r"DP=(\d+)", expand=False).astype(int))
for r in good[good["depth"] < 10].itertuples():
    print(f"too few reads {r.CHROM}:{r.POS} {r.depth}")
kept = good[good["depth"] >= 10]
print(f"mean depth {good['depth'].mean():.1f}")
print(f"kept {len(kept)}")

# Step 5: transitions and transversions
changes = [pair in TRANSITIONS for pair in snps(kept)]
ti, tv = sum(changes), len(changes) - sum(changes)
print(f"transitions {ti} transversions {tv} ratio {ti / tv:.2f}")

# Step 6: one copy or both?
two = (kept["patient1"] == "1/1").sum()
print(f"genotypes {counts(kept['patient1'])}")
print(f"heterozygous to homozygous {(len(kept) - two) / two:.2f}")

# Step 7: count for each chromosome
print(counts(kept["CHROM"]))

# Step 8: which genes are they in?
genes = pd.DataFrame({
    "gene": ["GENE1", "GENE2", "GENE3", "GENE4"],
    "CHROM": ["chr1", "chr1", "chr2", "chrX"],
    "start": [10000, 12400, 23500, 33500],
    "end": [10800, 14200, 26000, 35000],
})
pairs = kept.merge(genes, on="CHROM")
hits = pairs[(pairs["POS"] > pairs["start"]) & (pairs["POS"] <= pairs["end"])]
print(f"in a gene {len(hits)} of {len(kept)}")
print(counts(hits["gene"]))

# Step 9: save the good ones
kept.drop(columns="depth").rename(columns={"CHROM": "#CHROM"}).to_csv("out/biopython-kept.vcf", sep="\t", index=False)
print(f"saved {len(pd.read_csv('out/biopython-kept.vcf', sep='	'))} variants")
