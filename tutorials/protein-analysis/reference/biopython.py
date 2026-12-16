# The protein tutorial with Biopython: the expected output.
# https://biolang.dev/docs/tutorials/protein-analysis.html
import csv

from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.SeqUtils.ProtParam import ProteinAnalysis

# Step 1: read the proteins
proteins = list(SeqIO.parse("data/haemoglobin.fasta", "fasta"))
names = [p.id.split("|")[2] for p in proteins]
alpha, beta, mouse = [str(p.seq) for p in proteins]
for name, seq in zip(names, [alpha, beta, mouse]):
    print(f"{name} {len(seq)} amino acids")

# Step 2: what is it made of?
letters = ProteinAnalysis(beta).count_amino_acids()
print(f"leucine {letters['L']} histidine {letters['H']} cysteine {letters['C']}")

# Step 3: weight and charge
properties = [ProteinAnalysis(seq) for seq in (alpha, beta, mouse)]
for name, p in zip(names, properties):
    print(f"{name} {p.molecular_weight() / 1000:.1f} kDa, isoelectric point {p.isoelectric_point():.2f}")

# Step 4: find a letter
print("cysteines at " + ", ".join(str(i) for i, letter in enumerate(beta, 1) if letter == "C"))

# Step 5: make the sickle cell change
sickle = beta[:6] + "V" + beta[7:]
print(f"healthy {beta[:10]}")
print(f"sickle  {sickle[:10]}")

# Step 6: what does the change do?
blosum = substitution_matrices.load("BLOSUM62")
print(f"score E to V {blosum['E', 'V']:.0f}, E to D {blosum['E', 'D']:.0f}")
changed = ProteinAnalysis(sickle)
print(f"charge {properties[1].charge_at_pH(7):.2f} to {changed.charge_at_pH(7):.2f}")
print(f"hydropathy {properties[1].gravy():.3f} to {changed.gravy():.3f}")

# Step 7: align the two chains
# The first letter of a gap costs 11 and each further one 1.
aligner = PairwiseAligner(substitution_matrix=blosum, open_gap_score=-11, extend_gap_score=-1)
print(f"alpha and beta score {aligner.score(alpha, beta):.0f}")

# Step 8: compare with the mouse
species = aligner.align(beta, mouse)[0]
pairs = list(zip(species[0], species[1]))
differences = [f"{a}{i}{b}" for i, (a, b) in enumerate(pairs, 1) if a != b]
print(f"human and mouse score {species.score:.0f}, same {len(pairs) - len(differences)} of {len(pairs)}")
print("first differences " + " ".join(differences[:5]))

# Step 9: save a table
with open("out/biopython-proteins.csv", "w", newline="") as handle:
    writer = csv.writer(handle)
    writer.writerow(["name", "weight"])
    writer.writerows([name, p.molecular_weight()] for name, p in zip(names, properties))
with open("out/biopython-proteins.csv") as handle:
    print(f"saved {len(list(csv.DictReader(handle)))} rows")
