# Hello Genomics: the ten steps of the first BioLang tutorial, in Biopython.
# https://biolang.dev/docs/tutorials/hello-genomics.html
from Bio.Seq import Seq
from Bio.SeqUtils import gc_fraction, nt_search


# Biopython's Seq carries no alphabet, so the kind is told from the letters.
def molecule_type(s):
    letters = set(str(s))
    if letters <= set("ACGTN"):
        return "DNA"
    if letters <= set("ACGUN"):
        return "RNA"
    return "Protein"


# Step 1: a DNA sequence
seq = Seq("ATGCGATCGATCGATCG")
print(f"sequence {seq}")
print(f"length {len(seq)}")
print(f"type {molecule_type(seq)}")

# Step 2: base composition and GC content
print(f"base_counts A {seq.count('A')} C {seq.count('C')} G {seq.count('G')} T {seq.count('T')}")
gc = gc_fraction(seq)
print(f"gc_content {gc:.4f}")
print(f"at_content {1.0 - gc:.4f}")

# Step 3: reverse complement, and back again
forward = Seq("ATGCGATCG")
revcomp = forward.reverse_complement()
print(f"reverse_complement {revcomp}")
print(f"round_trip {str(revcomp.reverse_complement() == forward).lower()}")

# Step 4: transcription, DNA to RNA
rna = forward.transcribe()
print(f"transcription {rna}")
print(f"type {molecule_type(rna)}")

# Step 5: translation, up to the first stop codon
protein = Seq("ATGGCTAGCAAATGA").transcribe().translate(to_stop=True)
print(f"translation {protein}")
print(f"type {molecule_type(protein)}")

# Step 6: slices, counted from 0, the end left out
print(f"first_five {seq[0:5]}")
print(f"rest {seq[5:len(seq)]}")
print(f"first_codon {seq[0:3]}")

# Step 7: classifying
gc = gc_fraction(forward)
gc_class = "high GC" if gc > 0.6 else "medium GC" if gc > 0.4 else "low GC"
print(f"class {gc_class}")
print(f"starts_with_ATG {str(forward[0:3] == Seq('ATG')).lower()}")

# Step 8: a small report
gene = Seq("ATGGCTAGCAAATTTCCCGGGATCGATCGATCGATGA")
length = len(gene)
# The last base is not a whole codon, so it is left out of the translation.
protein = gene[: length // 3 * 3].transcribe().translate(to_stop=True)
starts = nt_search(str(gene), "ATG")[1:]  # the pattern comes first
print(f"report length {length} bp")
print(f"report GC {gc_fraction(gene) * 100:.2f}%")
print(f"report protein {protein} ({len(protein)} aa)")
print(f"report ATG sites [{', '.join(str(p) for p in starts)}]")
for base in "ATGC":
    count = gene.count(base)
    print(f"{base} {'#' * count} ({count})")

# Step 9: joining sequences
result = Seq("ATG")
for codon in ["GCT", "TAA"]:
    result = result + Seq(codon)
print(f"joined {result}")


# Step 10: a function of your own
def classify_gc(s):
    gc = gc_fraction(s)
    return "high" if gc >= 0.6 else "medium" if gc >= 0.4 else "low"


for s in [Seq("ATGCCCGGGAAATTT"), Seq("GGCGCGCGCGCGCGC"), Seq("AAATTTAAATTTAAAT")]:
    has_start = str(s[0:3] == Seq("ATG")).lower()
    print(f"summary length {len(s)} GC {classify_gc(s)} start {has_start}")
