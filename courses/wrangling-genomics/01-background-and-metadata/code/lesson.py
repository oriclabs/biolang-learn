"""Background and metadata: what the course's table says about the clones of the Ara-3
population of the E. coli long-term evolution experiment, one row a clone, and which three
of them the course goes on to work with.
"""
import biolang as bl

# Read the metadata.
meta = bl.read_csv("data/Ecoli_metadata_composite.csv")

print(f"rows {len(meta)} columns {len(meta.columns)}")
print(f"columns {' '.join(meta.columns)}")

# How many generations are there?
clones = meta.to_dicts()
generations = {}
for m in sorted(clones, key=lambda m: m["generation"]):
    generations[m["generation"]] = generations.get(m["generation"], 0) + 1

print(f"generations {len(generations)}, from {min(generations)} to {max(generations)}")

# How many clones use citrate, and how many are mutators?
cit = sum(m["cit"] == "plus" for m in clones)
mutators = sum(m["mutator"] == "plus" for m in clones)

print(f"citrate+ {cit}")
print(f"mutators {mutators}")

# Which three clones does the course work with?
runs = ["SRR2589044", "SRR2584863", "SRR2584866"]
keep = ["run", "strain", "generation", "mutator", "cit", "read_type", "read_length", "sequencing_depth"]
three = [{k: m[k] for k in keep} for m in sorted(clones, key=lambda m: m["generation"]) if m["run"] in runs]

for m in three:
    print(f"{m['run']} {m['strain']} generation {m['generation']} mutator {m['mutator']} {m['read_type']} {m['read_length']:g} bp depth {m['sequencing_depth']:g}")

# Save the results.
bl.write_csv(bl.table([{"generation": g, "clones": n} for g, n in generations.items()]), "generations.csv")

bl.write_csv(bl.table(three), "samples.csv")
