# Which intervals lie on each other? CpG islands, exons, GWAS SNPs and chromatin states.
import bioframe as bf
import pandas as pd

answers = []


def answer(question, sizes):
    answers.append({"question": question, "lines": len(sizes), "bases": int(sizes.sum())})


# Which parts of the CpG islands lie in exons?
islands = pd.read_csv("data/cpg.bed", sep="\t", names=["chrom", "start", "end", "name"])
exons = pd.read_csv("data/exons.bed", sep="\t", names=["chrom", "start", "end", "name", "score", "strand"])
pairs = bf.overlap(islands, exons, how="inner", return_overlap=True, suffixes=("", "_exon"))
shared = pairs["overlap_end"] - pairs["overlap_start"]
print(pairs[["chrom", "overlap_start", "overlap_end", "name"]].head(5).to_string())
answer("parts", shared)

# Which exon does each island meet?
print(pairs[["name", "start", "end", "name_exon", "start_exon", "end_exon"]].head(5).to_string())

# How many bases do they share?
print(pairs.assign(bases=shared)[["name", "name_exon", "bases"]].head(10).to_string())

# How many exons does each island meet?
counts = bf.count_overlaps(islands, exons)
print(counts.head(10).to_string())
some = counts[counts["count"] > 0]
answer("with_exon", some["end"] - some["start"])

# Which islands meet no exon?
none = bf.setdiff(islands, exons)
print(none.head(10).to_string())
answer("without_exon", none["end"] - none["start"])

# Which exons cover at least half of an island?
half = shared >= 0.5 * (pairs["end"] - pairs["start"])
print(pairs.assign(bases=shared)[half][["name", "name_exon", "bases"]].head(10).to_string())
answer("half", shared[half])

# What changes when the files are sorted?
snps = pd.read_csv("data/gwas.bed", sep="\t", names=["chrom", "start", "end", "name"])
states = pd.read_csv("data/hesc.chromHmm.bed", sep="\t", names=["chrom", "start", "end", "name"])
marked = bf.overlap(snps, states, how="inner", return_overlap=True)
print("SNPs in a chromatin state:", len(marked))
answer("snps_in_states", marked["overlap_end"] - marked["overlap_start"])

# What do several files say at once?
for name, other in [("cpg", islands), ("gwas", snps), ("chromhmm", states)]:
    found = bf.overlap(exons[["chrom", "start", "end"]], other[["chrom", "start", "end"]], how="inner", return_overlap=True)
    print(name, len(found))
    answer("exons_" + name, found["overlap_end"] - found["overlap_start"])
result = pd.DataFrame(answers)
result.to_csv("overlaps.csv", index=False, lineterminator="\n")
print(result.to_string())
