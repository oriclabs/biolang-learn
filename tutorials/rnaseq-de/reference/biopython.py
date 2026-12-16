# The RNA-seq tutorial with pandas and SciPy, as Biopython has no such models:
# the expected output. The moderated test is written out from Smyth (2004).
# https://biolang.dev/docs/tutorials/rnaseq-de.html
import numpy as np
import pandas as pd
from scipy import optimize, special, stats

# Step 1: read the counts and the samples
counts = pd.read_csv("data/airway_counts.tsv", sep="\t", index_col="gene")
samples = pd.read_csv("data/airway_samples.tsv", sep="\t", index_col="sample")
print(f"genes {len(counts)} samples {len(samples)}")

# Step 2: leave out genes with hardly any reads
counts = counts[(counts >= 10).sum(axis=1) >= 4]  # at least 10 reads in at least 4 samples
print(f"genes left {len(counts)}")

# Step 3: how deeply was each sample sequenced?
totals = counts.sum()
logs = np.log(counts[(counts > 0).all(axis=1)])
factors = np.exp(logs.sub(logs.mean(axis=1), axis=0).median())  # the median ratio to the genes' geometric means
for s in counts.columns:
    print(f"{s} {totals[s] / 1e6:.1f} million reads, factor {factors[s]:.3f}")

# Step 4: make the samples comparable
logs = np.log2(counts / (factors * totals.mean()) * 1e6 + 1)
print(f"{logs.index[0]} {logs.iloc[0, 0]:.2f} {logs.iloc[0, 1]:.2f}")

# Step 5: describe the experiment
cells = pd.get_dummies(samples["cell"], drop_first=True, dtype=float)
design = np.column_stack([np.ones(len(samples)), cells, samples["dex"] == "trt"])

# Step 6: test every gene
y = logs.to_numpy()
inverse = np.linalg.inv(design.T @ design)
beta = y @ design @ inverse  # least squares, gene by gene
df = design.shape[0] - design.shape[1]
variance = ((y - beta @ design.T) ** 2).sum(axis=1) / df
# Draw each gene's variance towards a common value, as eight samples are few.
e = np.log(variance) - special.digamma(df / 2) + np.log(df / 2)
spread = e.var(ddof=1) - special.polygamma(1, df / 2)
half = optimize.brentq(lambda x: special.polygamma(1, x) - spread, 1e-6, 1e6, xtol=1e-14)
prior = np.exp(e.mean() + special.digamma(half) - np.log(half))
moderated = (2 * half * prior + df * variance) / (2 * half + df)
t = beta[:, -1] / np.sqrt(moderated * inverse[-1, -1])
results = pd.DataFrame({"log2fc": beta[:, -1], "pvalue": 2 * stats.t.sf(abs(t), 2 * half + df)}, index=counts.index)
results["padj"] = stats.false_discovery_control(results["pvalue"])
changed = results[results["padj"] < 0.05]
print(f"tested {len(results)} changed {len(changed)}")

# Step 7: up or down, and by how much?
print(f"at least doubled {(changed['log2fc'] >= 1).sum()}")
print(f"at least halved {(changed['log2fc'] <= -1).sum()}")

# Step 8: look at genes named in the paper
known = {"DUSP1": "ENSG00000120129", "PER1": "ENSG00000179094", "TSC22D3": "ENSG00000157514", "CRISPLD2": "ENSG00000103196"}
for name, gene in known.items():
    r = results.loc[gene]
    print(f"{name} {2 ** r['log2fc']:.1f} times, adjusted p {r['padj']:.5f}")

# Step 9: save the genes that changed
changed.to_csv("out/biopython-changed.csv")
print(f"saved {len(pd.read_csv('out/biopython-changed.csv'))} genes")
