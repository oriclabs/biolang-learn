# The same 26 reads in Python.
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

# Look at the reads.
genes = {"ACTB": "GCTATTCTCGCAGCTCACCATGGATGATGA", "ARL1": "TTGACGGTACCAGATGTTGAAGGCAAATCC", "CD14": "CCAGTCACGTTAGGCGATCTTGAACCGTAT"}
samples = {"ACGT": "A", "TGCA": "B"}
known = ["AACCGG", "CCTTAA", "GGAATT", "TTGGCC"]
molecules = [
    ("ACGT", "AACCGG", "CCCT", "ACTB", 5), ("ACGT", "AACCGG", "GATC", "ACTB", 1), ("ACGT", "AACCGG", "AAGT", "ARL1", 1), ("ACGT", "AACCGG", "TTCA", "ARL1", 1),
    ("ACGT", "CCTTAA", "CAGA", "ACTB", 3), ("ACGT", "CCTTAA", "GGTA", "CD14", 4), ("ACGT", "CCTTAA", "TACG", "CD14", 2),
    ("TGCA", "GGAATT", "ATAT", "ACTB", 2), ("TGCA", "GGAATT", "CGCG", "ARL1", 1), ("TGCA", "GGAATT", "ACAC", "CD14", 1), ("TGCA", "GGAATT", "GTGT", "CD14", 1),
    ("TGCA", "AACCGG", "CCCT", "ACTB", 2)]
reads = [[index, barcode + umi, genes[gene]] for index, barcode, umi, gene, copies in molecules for _ in range(copies)]
reads[3][1] = "AACCGTCCCT"
reads += [["ACGT", "CACACAGGGG", genes["ACTB"]], ["TGCA", "GGAATTTTTT", "AAAAAAAAAACCCCCCCCCCGGGGGGGGGG"]]
reads = pd.DataFrame(reads, columns=["index", "read1", "read2"])
print(len(reads), "reads")


# Repair the barcodes.
def repair(barcode):
    near = [k for k in known if sum(a != b for a, b in zip(k, barcode)) <= 1]
    return near[0] if len(near) == 1 else None


reads["barcode"] = reads.read1.str[:6].map(repair)
reads["umi"] = reads.read1.str[6:]
with_cell = reads.dropna(subset="barcode")

# Find the gene.
name_of = {sequence: gene for gene, sequence in genes.items()}
mapped = with_cell.assign(cell=with_cell["index"].map(samples) + "_" + with_cell.barcode, gene=with_cell.read2.map(name_of)).dropna(subset="gene")

# Count molecules, not reads.
unique_molecules = mapped.drop_duplicates(["cell", "gene", "umi"])
steps = pd.DataFrame({"step": ["all", "known barcode", "in a gene", "different molecules"], "reads": [len(reads), len(with_cell), len(mapped), len(unique_molecules)]})
print(steps)
steps.to_csv("steps.csv", index=False)

# Build the count matrix.
matrix = pd.crosstab(unique_molecules.gene, unique_molecules.cell)
print(matrix)
matrix.to_csv("matrix.csv")
pairs = pd.DataFrame({"reads": pd.crosstab(mapped.cell, mapped.gene).stack(), "molecules": matrix.T.stack()}).reset_index()
pairs.insert(0, "row", pairs.cell + " " + pairs.gene)
pairs[["row", "reads", "molecules"]].to_csv("pairs.csv", index=False)
figure, axes = plt.subplots(1, 4, figsize=(8, 3), sharey=True, layout="constrained")
for axis, (cell, mine) in zip(axes, pairs.groupby("cell")):
    mine.plot.bar(x="gene", y=["molecules", "reads"], ax=axis, title=cell, legend=cell == "A_AACCGG", rot=0, xlabel="Gene", ylabel="Count")
figure.savefig("counts.svg")
