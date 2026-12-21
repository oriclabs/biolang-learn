# The RNAseq123 workflow's "Data packaging" in Python, written by us: pandas reads GEO's count
# files, and sqlite3 reads the two annotation databases Mus.musculus draws on, joined as
# select(Mus.musculus, ..., columns = c("SYMBOL", "TXCHROM")) joins them.
import sqlite3

import pandas as pd

# Read in the count data.
files = ["GSM1545535_10_6_5_11.txt", "GSM1545536_9_6_5_11.txt", "GSM1545538_purep53.txt",
         "GSM1545539_JMS8-2.txt", "GSM1545540_JMS8-3.txt", "GSM1545541_JMS8-4.txt",
         "GSM1545542_JMS8-5.txt", "GSM1545544_JMS9-P7c.txt", "GSM1545545_JMS9-P8c.txt"]
print(pd.read_csv(f"data/{files[0]}.gz", sep="\t", nrows=5))
tables = [pd.read_csv(f"data/{f}.gz", sep="\t") for f in files]
genes = tables[0]["EntrezID"].astype(str).tolist()
print("same genes in every file:", all(t["EntrezID"].astype(str).tolist() == genes for t in tables))

# Organise the sample information.
samples = [f[11:].replace(".txt", "") for f in files]
counts = pd.DataFrame({s: t["Count"].to_numpy() for s, t in zip(samples, tables)}, index=genes)
print(f"genes: {len(genes)}, samples: {len(samples)}")
info = pd.DataFrame({"sample": samples, "file": files,
                     "group": ["LP", "ML", "Basal", "Basal", "ML", "LP", "Basal", "ML", "LP"],
                     "lib_size": counts.sum().to_numpy(), "norm_factor": 1.0,
                     "lane": ["L004"] * 3 + ["L006"] * 4 + ["L008"] * 2})
print(info)

# Organise the gene annotations.
org = sqlite3.connect("file:data/org.Mm.eg.sqlite?mode=ro", uri=True)
tx = sqlite3.connect("file:data/TxDb.Mmusculus.UCSC.mm10.knownGene.sqlite?mode=ro", uri=True)
symbol_of = dict(org.execute("SELECT g.gene_id, i.symbol FROM genes g JOIN gene_info i ON g._id = i._id"))
chroms_of = {}
for gene, chrom, _ in tx.execute(
        "SELECT g.gene_id, t.tx_chrom, MIN(t._tx_id) AS first FROM gene g JOIN transcript t "
        "ON g._tx_id = t._tx_id GROUP BY g.gene_id, t.tx_chrom ORDER BY g.gene_id, first"):
    chroms_of.setdefault(gene, []).append(chrom)
annotation = pd.DataFrame([{"gene": g, "symbol": symbol_of.get(g), "chrom": c}
                           for g in genes for c in chroms_of.get(g, [None])])
print(annotation.head(6))
doubled = [g for g in genes if len(chroms_of.get(g, [])) > 1]
print(f"annotation rows: {len(annotation)}, on more than one chromosome: {len(doubled)}")
print(annotation[annotation["gene"] == doubled[0]])

# Keep the first chromosome of each gene.
gene_table = annotation.drop_duplicates("gene")
print(f"annotated genes: {len(gene_table)}, without a symbol: {gene_table['symbol'].isna().sum()}")

# Save the results.
info[["sample", "group", "lane", "lib_size"]].to_csv("samples.csv", index=False)
gene_table.rename(columns={"chrom": "chromosome"}).to_csv("genes.csv", index=False)
counts.rename_axis("gene").reset_index().to_csv("counts.csv", index=False)
