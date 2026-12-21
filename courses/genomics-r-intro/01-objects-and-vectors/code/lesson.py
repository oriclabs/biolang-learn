"""Objects, types and vectors: the first steps of the course, in Python with BioLang.
No data file: every value is typed in, as the course does.
"""
import math

import biolang as bl

# Create objects.
# `=` gives a value a name. The course writes `first_value <- 1`.
first_value = 1
human_chr_number = 23
gene_name = "pten"
ensemble_url = "ftp://ftp.ensemblgenomes.org/pub/bacteria/release-39/fasta/bacteria_5_collection/escherichia_coli_b_str_rel606/"
human_diploid_chr_num = 2 * human_chr_number
print(f"human_diploid_chr_num {human_diploid_chr_num}")
# A name can be given a new value; the old one is gone.
gene_name = "tp53"
print(f"gene_name {gene_name}")

# Find the type of an object.
# BioLang's typeof() names the type each value has once it is in BioLang.
chromosome_name = "chr02"
od_600_value = 0.47
chr_position = "1001701"
spock = True
print(f"types {bl.typeof(chromosome_name)} {bl.typeof(od_600_value)} {bl.typeof(chr_position)} {bl.typeof(spock)}")

# Do arithmetic.
golden = (1 + (5 ** 0.5)) / 2
print(f"golden ratio {golden:.6f}")
print(f"human_chr_number times 2 {human_chr_number * 2}")
print(f"rounded {round((1 + math.sqrt(5)) / 2, 3)}")

# Make vectors.
# R's vector is a Python list: [ ... ] instead of c( ... ).
snp_genes = ["OXTR", "ACTN3", "AR", "OPRM1"]
print(f"snp_genes {len(snp_genes)}: {' '.join(snp_genes)}")
snps = ["rs53576", "rs1815739", "rs6152", "rs1799971"]
snp_chromosomes = ["3", "11", "X", "6"]
snp_positions = [8762685, 66560624, 67545785, 154039662]

# Pick values by their position.
# Python counts from 0, R from 1: R's snps[3] is snps[2] here.
print(f"third {snps[2]}")
print(f"first to third {' '.join(snps[0:3])}")
print(f"first, third and fourth {' '.join(snps[i] for i in [0, 2, 3])}")

# Add and remove values.
snp_genes = snp_genes + ["CYP1A1", "APOA5"]
print(f"added {' '.join(snp_genes)}")
# R's snp_genes[-6] leaves out the sixth value.
snp_genes = snp_genes[0:5]
print(f"removed {' '.join(snp_genes)}")
# R fills the gap with NA when it puts a value at position 7: Python's missing value is None.
snp_genes = snp_genes + [None, "APOA5"]
na = lambda xs: " ".join("NA" if x is None else x for x in xs)
print(f"with a gap {na(snp_genes)}")

# Pick values by a test.
low = lambda xs: " ".join(str(x).lower() for x in xs)
print(f"above 100 Mb {' '.join(str(p) for p in snp_positions if p > 100000000)}")
print(f"tests {low(p > 100000000 for p in snp_positions)}")
above = [i for i, p in enumerate(snp_positions) if p > 100000000]
print(f"position of those {' '.join(str(i + 1) for i in above)} (counted from 1, as R does)")
snp_marker_cutoff = 100000000
print(f"above the cutoff {' '.join(str(p) for p in snp_positions if p > snp_marker_cutoff)}")

# Find missing values and members.
print(f"missing {low(g is None for g in snp_genes)}")
print(f"in snp_genes {low(g in snp_genes for g in ['ACTN3', 'APOA5', 'actn3'])}")

# Grow the vectors together.
snps = snps + ["rs662799"]
snp_chromosomes = snp_chromosomes + ["11"]
snp_positions = snp_positions + [116792991]
print(f"snps {' '.join(snps)}")
print(f"snp_chromosomes {' '.join(snp_chromosomes)}")
print(f"snp_positions {' '.join(str(p) for p in snp_positions)}")
snp_genes = [g for i, g in enumerate(snp_genes) if i != 4] + [None, None]
print(f"snp_genes {na(snp_genes)}")
# R turns a mix of text and numbers into text; a Python list keeps each value's type.
combined = [snp_genes[0], snps[0], snp_chromosomes[0], snp_positions[0]]
print(f"combined {' '.join(str(x) for x in combined)}")

# Keep related vectors together.
# R's named list is a Python dict: each field is reached by its name.
snp_data = {"genes": snp_genes, "refference_snp": snps, "chromosome": snp_chromosomes, "position": snp_positions}
print(f"position {' '.join(str(p) for p in snp_data['position'])}")
print(f"first position {snp_data['position'][0]}")
