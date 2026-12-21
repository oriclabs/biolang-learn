# Background and metadata with pandas: the course's table of Ara-3 clones.
import pandas as pd

# Read the metadata.
# "None" is a mutator status here, not a missing value: only empty cells are missing.
meta = pd.read_csv("data/Ecoli_metadata_composite.csv", keep_default_na=False, na_values=[""])

print(f"rows {meta.shape[0]} columns {meta.shape[1]}")
print("columns", " ".join(meta.columns))

# How many generations are there?
generations = meta["generation"].value_counts().sort_index().rename_axis("generation").reset_index(name="clones")

print(f"generations {len(generations)}, from {generations.generation.min()} to {generations.generation.max()}")

# How many clones use citrate, and how many are mutators?
cit = (meta.cit == "plus").sum()
mutators = (meta.mutator == "plus").sum()

print(f"citrate+ {cit}")
print(f"mutators {mutators}")

# Which three clones does the course work with?
runs = ["SRR2589044", "SRR2584863", "SRR2584866"]
three = meta[meta.run.isin(runs)].sort_values("generation")[
    ["run", "strain", "generation", "mutator", "cit", "read_type", "read_length", "sequencing_depth"]]

for m in three.itertuples():
    print(f"{m.run} {m.strain} generation {m.generation} mutator {m.mutator} {m.read_type} {m.read_length:g} bp depth {m.sequencing_depth:g}")

# Save the results.
generations.to_csv("generations.csv", index=False)

three.to_csv("samples.csv", index=False)
