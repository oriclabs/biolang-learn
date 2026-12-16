# The enrichment tutorial with pandas and SciPy, as Biopython has no such test:
# the expected output. https://biolang.dev/docs/tutorials/enrichment.html
import pandas as pd
from scipy import stats

# Step 1: read the results for every gene
results = pd.read_csv("data/steroid_results.csv")
print(f"genes measured {len(results)}")

# Step 2: take the genes that were turned down
down = results[(results["padj"] < 0.05) & (results["log2fc"] <= -1)]
print(f"turned down {len(down)}")

# Step 3: read the pathways
pathways = {}
with open("data/reactome.gmt", encoding="utf-8") as handle:
    for line in handle:
        name, _, *genes = line.rstrip("\n").split("\t")
        pathways[name] = set(genes)
print(f"pathways {len(pathways)}")

# Step 4: keep only what could have been found
background = set(results["gene"]) & set().union(*pathways.values())
hits = set(down["gene"]) & background
sets = {name: genes & background for name, genes in pathways.items()}
sets = {name: genes for name, genes in sets.items() if 10 <= len(genes) <= 500}
print(f"genes in a pathway {len(background)}, turned down {len(hits)}")
print(f"pathways to test {len(sets)}")

# Step 5: look at one pathway
one = sets["Interleukin-4 and Interleukin-13 signaling"]
found = len(one & hits)
print(f"found {found} of {len(one)}, by chance {len(one) * len(hits) / len(background):.1f}")

# Step 6: could that be luck?
p = stats.hypergeom.sf(found - 1, len(background), len(one), len(hits))
print(f"p {p:.7f}")

# Step 7: test every pathway
enriched = pd.DataFrame({"genes": {n: len(g) for n, g in sets.items()}, "overlap": {n: len(g & hits) for n, g in sets.items()}})
enriched["p"] = stats.hypergeom.sf(enriched["overlap"] - 1, len(background), enriched["genes"], len(hits))
enriched["fdr"] = stats.false_discovery_control(enriched["p"])
enriched = enriched.sort_values("p")
significant = enriched[enriched["fdr"] < 0.05]
print(f"significant {len(significant)}")

# Step 8: read the top of the list
for r in enriched.head(5).itertuples():
    print(f"{r.Index}: {r.overlap} of {r.genes}, adjusted p {r.fdr:.6f}")

# Step 9: save the pathways
significant.to_csv("out/biopython-pathways.csv")
print(f"saved {len(pd.read_csv('out/biopython-pathways.csv'))} pathways")
