# The rnaseqGene workflow's "Preparing quantification input to DESeq2" in Python: pandas reads
# Salmon's quant.sf and the GENCODE annotation and adds transcripts up per gene by tximport's
# rules, and rdata reads the airway package's gse.rda as R saved it.
import gzip
import re
import warnings

import pandas as pd
import rdata

# Find the files.
samples = pd.read_csv("data/sample_table.csv", index_col=0)
print(f"samples {len(samples)} x {samples.shape[1]} columns")
print(samples[["cell", "dex", "Run"]])
two = samples.head(2).copy()
two["files"] = [f"data/{run}_quant.sf.gz" for run in two["Run"]]

# Read the transcripts.
quants = {run: pd.read_csv(f"data/{run}_quant.sf.gz", sep="\t", index_col="Name") for run in two["Run"]}
first = quants[two["Run"].iloc[0]]
print(f"transcripts {len(first)} x {len(quants)} samples")
print("first: " + " ".join(first.index[:6]))

# Find each transcript's gene.
# The transcript lines of GENCODE 29 give each transcript its gene and place.
rows = []
with gzip.open("data/gencode.v29.annotation.gtf.gz", "rt") as gtf:
    for line in gtf:
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if f[2] != "transcript":
            continue
        rows.append((re.search(r'transcript_id "([^"]+)"', f[8]).group(1), re.search(r'gene_id "([^"]+)"', f[8]).group(1),
                     f[0], int(f[3]), int(f[4]), f[6]))
tx = pd.DataFrame(rows, columns=["transcript", "gene", "seqnames", "start", "end", "strand"]).set_index("transcript")
print(f"GENCODE 29 transcripts {len(tx)}")
gene_of = tx["gene"].reindex(first.index)
print(f"transcripts without a gene in the GTF: {gene_of.isna().sum()}")

# Add them up per gene.
# Reads and TPM add up; the length is the TPM-weighted mean of the effective lengths, and where a
# gene has no TPM, its mean over the samples where it has some, or else the mean of its
# transcripts' mean lengths (tximport's rule).
genes = pd.DataFrame(index=sorted(gene_of.unique()))
genes.index.name = "gene"
mean_length = pd.concat([q["EffectiveLength"] for q in quants.values()], axis=1).mean(axis=1)
fallback_tx = mean_length.groupby(gene_of).mean()
lengths = {}
for run, q in quants.items():
    genes[f"counts_{run}"] = q["NumReads"].groupby(gene_of).sum()
    tpm = q["TPM"].groupby(gene_of).sum()
    genes[f"abundance_{run}"] = tpm
    lengths[run] = (q["TPM"] * q["EffectiveLength"]).groupby(gene_of).sum() / tpm.where(tpm > 0)
known = pd.DataFrame(lengths).mean(axis=1, skipna=True)
fallback = known.fillna(fallback_tx)
for run in quants:
    genes[f"length_{run}"] = lengths[run].fillna(fallback)
genes = genes[[c for run in quants for c in (f"counts_{run}", f"abundance_{run}", f"length_{run}")]]
print(f"genes {len(genes)} x {len(quants)} samples")
print("first: " + " ".join(genes.index[:6]))
print(genes.head(3))
print("reads per sample: " + " ".join(f"{genes[f'counts_{run}'].sum():.0f}" for run in quants))

# Where each gene lies.
place = tx.groupby("gene").agg(seqnames=("seqnames", "first"), start=("start", "min"), end=("end", "max"), strand=("strand", "first"))
genes = genes.join(place)
print(genes[["seqnames", "start", "end", "strand"]].head(3))
genes.reset_index().to_csv("genes_two_samples.csv", index=False)

# The whole experiment.
with warnings.catch_warnings():
    # rdata has no Python class for Bioconductor's: it gives their parts as they are stored.
    warnings.simplefilter("ignore")
    gse = rdata.conversion.convert(rdata.parser.parse_file("data/gse.rda"))["gse"]
assays = gse.assays.data.listData
counts = assays["counts"]
names = [str(n) for n in gse.rowRanges.ranges.NAMES]
columns = list(counts.coords[counts.dims[1]].values)
print(f"gse: {counts.shape[0]} genes x {counts.shape[1]} samples, assays {' '.join(assays)}")
for i in range(3):
    print(f"  {names[i]} " + " ".join(f"{x:.3f}" for x in counts.values[i]))
reads = counts.values.sum(axis=0)
print("reads: " + ", ".join(f"{c} {r:.0f}" for c, r in zip(columns, reads)))

# The parts of a SummarizedExperiment.
rr = gse.rowRanges
unrun = lambda rle: [v for v, n in zip(rle.values, rle.lengths) for _ in range(n)]
ranges = pd.DataFrame({"gene": names, "seqnames": unrun(rr.seqnames), "start": rr.ranges.start,
                       "end": rr.ranges.start + rr.ranges.width - 1, "strand": unrun(rr.strand)})
print(ranges.head(5))
info = rr.seqinfo
print(f"seqinfo: {len(info.seqnames)} sequences ({int(sum(info.is_circular))} circular) from {info.genome[0]}")
cd = gse.colData.listData
samples_gse = pd.DataFrame({"sample": list(gse.colData.rownames), "donor": [str(x) for x in cd["donor"]],
                            "condition": [str(x) for x in cd["condition"]], "reads": reads})
print(samples_gse)
samples_gse.to_csv("samples.csv", index=False)
ranges.to_csv("gene_ranges.csv", index=False)
print("saved genes_two_samples.csv, samples.csv and gene_ranges.csv")
