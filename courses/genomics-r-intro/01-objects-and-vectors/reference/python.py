"""The course's episode "Introduction to R", step by step in plain Python (no BioLang).
Python's own type names are printed: str, float and bool.
"""
import math

# Create objects.
first_value = 1
human_chr_number = 23
gene_name = "pten"
ensemble_url = "ftp://ftp.ensemblgenomes.org/pub/bacteria/release-39/fasta/bacteria_5_collection/escherichia_coli_b_str_rel606/"
human_diploid_chr_num = 2 * human_chr_number
print(human_diploid_chr_num)
gene_name = "tp53"
del gene_name

# Find the type of an object.
chromosome_name = "chr02"
od_600_value = 0.47
chr_position = "1001701"
spock = True
print([type(x).__name__ for x in (chromosome_name, od_600_value, chr_position, spock)])

# Do arithmetic.
print((1 + (5 ** 0.5)) / 2)
print(human_chr_number * 2)
print(round((1 + math.sqrt(5)) / 2, 3))

# Make vectors.
snp_genes = ["OXTR", "ACTN3", "AR", "OPRM1"]
print(type(snp_genes).__name__, len(snp_genes), snp_genes)
snps = ["rs53576", "rs1815739", "rs6152", "rs1799971"]
snp_chromosomes = ["3", "11", "X", "6"]
snp_positions = [8762685, 66560624, 67545785, 154039662]

# Pick values by their position.
print(snps[2])
print(snps[0:3])
print([snps[i] for i in (0, 2, 3)])

# Add and remove values.
snp_genes = snp_genes + ["CYP1A1", "APOA5"]
print(snp_genes)
snp_genes = snp_genes[:5]
print(snp_genes)
snp_genes = snp_genes + [None, "APOA5"]
print(snp_genes)

# Pick values by a test.
print([p for p in snp_positions if p > 100000000])
print([p > 100000000 for p in snp_positions])
print([i + 1 for i, p in enumerate(snp_positions) if p > 100000000])
snp_marker_cutoff = 100000000
print([p for p in snp_positions if p > snp_marker_cutoff])

# Find missing values and members.
print([g is None for g in snp_genes])
print([g in snp_genes for g in ("ACTN3", "APOA5", "actn3")])

# Grow the vectors together.
snps.append("rs662799")
snp_chromosomes.append("11")
snp_positions.append(116792991)
print(snps, snp_chromosomes, snp_positions)
snp_genes = snp_genes[:4] + snp_genes[5:] + [None, None]
print(snp_genes)
combined = [snp_genes[0], snps[0], snp_chromosomes[0], snp_positions[0]]
print(combined, [type(x).__name__ for x in combined])

# Keep related vectors together.
snp_data = {"genes": snp_genes, "refference_snp": snps, "chromosome": snp_chromosomes, "position": snp_positions}
print(snp_data["position"])
print(snp_data["position"][0])
