# Merging, gaps and coverage: which parts of the genome do the exons cover, and how deep?
import bioframe as bf
import pandas as pd

answers = []


def answer(question, x):
    answers.append({"question": question, "lines": len(x), "bases": int((x["end"] - x["start"]).sum())})


# Which stretches do the exons cover?
exons = pd.read_csv("data/exons.bed", sep="\t", names=["chrom", "start", "end", "name", "score", "strand"])
merged = bf.merge(exons, min_dist=0)
print(merged.head(5).to_string())
answer("merged", merged)

# How many exons went into each stretch?
print(merged[["chrom", "start", "end", "n_intervals"]].head(5).to_string())
answer("several_exons", merged[merged["n_intervals"] > 1])

# What if stretches close together count as one?
near = bf.merge(exons, min_dist=1000)
print(near.head(5).to_string())
answer("within_1000", near)

# Which exons were merged?
close = bf.merge(exons, min_dist=90)
found = bf.overlap(close.head(3), exons, how="inner", suffixes=("", "_exon"))
print(found[["chrom", "start", "end", "name_exon"]].to_string())
answer("within_90", close)

# Which parts of the genome hold no exon?
sizes = pd.read_csv("data/genome.txt", sep="\t", names=["chrom", "end"])
genome = sizes.assign(start=0)[["chrom", "start", "end"]]
gaps = bf.subtract(genome, merged[["chrom", "start", "end"]])
print(gaps.head(5).to_string())
answer("no_exon", gaps)

# How much of the genome is covered once, twice or more?
# +1 where an exon starts, -1 where one ends; the running sum is the depth.
steps = pd.concat([exons[["chrom", "start"]].set_axis(["chrom", "start"], axis=1).assign(change=1),
                   exons[["chrom", "end"]].set_axis(["chrom", "start"], axis=1).assign(change=-1)])
steps = steps.groupby(["chrom", "start"], as_index=False)["change"].sum()
steps = steps[steps["change"] != 0]
steps["depth"] = steps.groupby("chrom")["change"].cumsum()
steps["end"] = steps.groupby("chrom")["start"].shift(-1)
depth = steps[steps["depth"] > 0].astype({"end": int})[["chrom", "start", "end", "depth"]]
for d in range(1, 6):
    some = depth[depth["depth"] == d]
    bases = (some["end"] - some["start"]).sum()
    print(d, bases, bases / sizes["end"].sum())
    answer(f"depth_{d}", some)

# Where is the genome covered, and how deep?
print(depth.head(5).to_string())
answer("covered", depth)

# Which CpG islands lie where at least ten exons do?
busy = bf.merge(depth[depth["depth"] >= 10])
islands = pd.read_csv("data/cpg.bed", sep="\t", names=["chrom", "start", "end", "name"])
counts = bf.count_overlaps(islands, busy)
there = counts[counts["count"] > 0]
print(there.head(5).to_string())
answer("busy_islands", there)
result = pd.DataFrame(answers)
result.to_csv("stretches.csv", index=False, lineterminator="\n")
print(result.to_string())
