# The comparing species tutorial with Biopython: the expected output.
# https://biolang.dev/docs/tutorials/multispecies.html
import re
from io import StringIO

import matplotlib
from Bio import AlignIO, Phylo
from Bio.Phylo.TreeConstruction import DistanceCalculator, DistanceTreeConstructor

matplotlib.use("Agg")

# Step 1: read the same gene of six species
genes = AlignIO.read("data/primate_cytb.fa", "fasta")
human = genes[0].seq
print(f"species {len(genes)}, bases {len(human)}")


# Step 2: compare each gene with the human one
def differ(a, b):
    return sum(x != y for x, y in zip(a, b))


for gene in genes[1:]:
    differences = differ(human, gene.seq)
    same = 100 * (1 - differences / len(human))
    print(f"{gene.id} {differences} differences, {same:.1f}% the same")

# Step 3: translate the genes
proteins = [gene.seq.translate(table=2, to_stop=True) for gene in genes]
print(f"mitochondrial code {len(proteins[0])} letters, standard code {len(human.translate(to_stop=True))}")

# Step 4: compare the proteins
print(", ".join(f"{gene.id} {differ(proteins[0], protein)}" for gene, protein in zip(genes[1:], proteins[1:])))

# Step 5: measure every pair
distances = DistanceCalculator("identity").get_distance(genes)
print(f"chimpanzee to gorilla {distances['chimpanzee', 'gorilla']:.4f}")

# Step 6: build the tree
tree = DistanceTreeConstructor().nj(distances)
tree.root_with_outgroup("macaque")
tree.ladderize()
for node in tree.get_nonterminals():
    node.name = None
text = StringIO()
Phylo.write(tree, text, "newick")
print(re.sub(":[0-9.]+", "", text.getvalue().strip()))

# Step 7: draw the tree
Phylo.draw(tree, do_show=False)
matplotlib.pyplot.savefig("out/biopython-tree.svg")
