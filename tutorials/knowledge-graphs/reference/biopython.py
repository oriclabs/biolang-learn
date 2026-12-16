# Knowledge graphs: the proteins around p53, as a network, with networkx.
import csv

import networkx as nx


def build(rows):
    g = nx.Graph()
    for row in rows:
        g.add_edge(row["protein_a"], row["protein_b"], score=float(row["score"]))
    return g


def show(g):
    for line in sorted(" ".join(sorted(part)) for part in nx.connected_components(g)):
        print(line)


# Step 1: which proteins touch each other
with open("data/p53_interactions.tsv") as file:
    interactions = list(csv.DictReader(file, delimiter="\t"))
print(f"{len(interactions)} interactions")

# Step 2: a graph of the surest ones
g = build(row for row in interactions if float(row["score"]) >= 0.95)
print(f"{g.number_of_nodes()} proteins, {g.number_of_edges()} interactions")

# Step 3: the neighbours of p53
print("TP53 touches", ", ".join(sorted(g["TP53"])))
print("and BAX:", "yes" if g.has_edge("TP53", "BAX") else "no")

# Step 4: the best connected
degrees = dict(sorted(g.degree()))
for name in sorted(degrees, key=degrees.get, reverse=True)[:3]:
    print(name, degrees[name])

# Step 5: a way through the network
print(" - ".join(nx.shortest_path(g, "RB1", "BAX")))

# Step 6: the parts it is made of
show(g)

# Step 7: the same with the less sure ones
show(build(interactions))

# Step 8: without p53
without = g.copy()
without.remove_node("TP53")
show(without)

# Step 9: one part by itself
repair = g.subgraph(["BRCA1", "BRCA2", "PALB2", "RAD51"])
print(f"{repair.number_of_nodes()} proteins, {repair.number_of_edges()} interactions")

# Step 10: who controls whom
controls = nx.DiGraph([("TP53", "MDM2"), ("MDM2", "TP53"), ("TP53", "CDKN1A"), ("CDKN1A", "CDK2"),
                       ("CDK2", "RB1"), ("RB1", "E2F1"), ("E2F1", "CCNE1"), ("CCNE1", "CDK2")])
print(" > ".join(nx.shortest_path(controls, "TP53", "CCNE1")))
if nx.has_path(controls, "CCNE1", "TP53"):
    print("back:", " > ".join(nx.shortest_path(controls, "CCNE1", "TP53")))
else:
    print("back: no way")
