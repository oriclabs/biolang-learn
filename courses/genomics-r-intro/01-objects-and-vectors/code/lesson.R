# Objects, types and vectors: the first steps of the course, in R with BioLang.
# No data file: every value is typed in, as the course does.
library(biolang)

# Create objects.
first_value <- 1
human_chr_number <- 23
gene_name <- "pten"
ensemble_url <- "ftp://ftp.ensemblgenomes.org/pub/bacteria/release-39/fasta/bacteria_5_collection/escherichia_coli_b_str_rel606/"
human_diploid_chr_num <- 2 * human_chr_number
cat(sprintf("human_diploid_chr_num %d\n", as.integer(human_diploid_chr_num)))
# A name can be given a new value; the old one is gone.
gene_name <- "tp53"
cat(sprintf("gene_name %s\n", gene_name))

# Find the type of an object.
# BioLang's typeof() names the type each value has once it is in BioLang.
chromosome_name <- "chr02"
od_600_value <- 0.47
chr_position <- "1001701"
spock <- TRUE
cat(sprintf("types %s %s %s %s\n", bl$typeof(chromosome_name), bl$typeof(od_600_value),
  bl$typeof(chr_position), bl$typeof(spock)))

# Do arithmetic.
golden <- (1 + (5 ** 0.5)) / 2
cat(sprintf("golden ratio %.6f\n", golden))
cat(sprintf("human_chr_number times 2 %d\n", as.integer(human_chr_number * 2)))
cat(sprintf("rounded %s\n", round((1 + sqrt(5)) / 2, digits = 3)))

# Make vectors.
snp_genes <- c("OXTR", "ACTN3", "AR", "OPRM1")
cat(sprintf("snp_genes %d: %s\n", length(snp_genes), paste(snp_genes, collapse = " ")))
snps <- c("rs53576", "rs1815739", "rs6152", "rs1799971")
snp_chromosomes <- c("3", "11", "X", "6")
snp_positions <- c(8762685, 66560624, 67545785, 154039662)
num <- function(x) format(x, scientific = FALSE, trim = TRUE)

# Pick values by their position.
# R counts from 1.
cat(sprintf("third %s\n", snps[3]))
cat(sprintf("first to third %s\n", paste(snps[1:3], collapse = " ")))
cat(sprintf("first, third and fourth %s\n", paste(snps[c(1, 3, 4)], collapse = " ")))

# Add and remove values.
snp_genes <- c(snp_genes, "CYP1A1", "APOA5")
cat(sprintf("added %s\n", paste(snp_genes, collapse = " ")))
snp_genes <- snp_genes[-6]
cat(sprintf("removed %s\n", paste(snp_genes, collapse = " ")))
snp_genes[7] <- "APOA5"
cat(sprintf("with a gap %s\n", paste(snp_genes, collapse = " ")))

# Pick values by a test.
low <- function(x) paste(tolower(as.character(x)), collapse = " ")
cat(sprintf("above 100 Mb %s\n", paste(num(snp_positions[snp_positions > 100000000]), collapse = " ")))
cat(sprintf("tests %s\n", low(snp_positions > 100000000)))
cat(sprintf("position of those %s (counted from 1, as R does)\n", paste(which(snp_positions > 100000000), collapse = " ")))
snp_marker_cutoff <- 100000000
cat(sprintf("above the cutoff %s\n", paste(num(snp_positions[snp_positions > snp_marker_cutoff]), collapse = " ")))

# Find missing values and members.
cat(sprintf("missing %s\n", low(is.na(snp_genes))))
cat(sprintf("in snp_genes %s\n", low(c("ACTN3", "APOA5", "actn3") %in% snp_genes)))

# Grow the vectors together.
snps <- c(snps, "rs662799")
snp_chromosomes <- c(snp_chromosomes, "11")
snp_positions <- c(snp_positions, 116792991)
cat(sprintf("snps %s\n", paste(snps, collapse = " ")))
cat(sprintf("snp_chromosomes %s\n", paste(snp_chromosomes, collapse = " ")))
cat(sprintf("snp_positions %s\n", paste(num(snp_positions), collapse = " ")))
snp_genes <- snp_genes[-5]
snp_genes <- c(snp_genes, NA, NA)
cat(sprintf("snp_genes %s\n", paste(snp_genes, collapse = " ")))
# R turns a mix of text and numbers into text.
combined <- c(snp_genes[1], snps[1], snp_chromosomes[1], num(snp_positions[1]))
cat(sprintf("combined %s\n", paste(combined, collapse = " ")))

# Keep related vectors together.
snp_data <- list(genes = snp_genes, refference_snp = snps, chromosome = snp_chromosomes, position = snp_positions)
cat(sprintf("position %s\n", paste(num(snp_data$position), collapse = " ")))
cat(sprintf("first position %s\n", num(snp_data$position[1])))
