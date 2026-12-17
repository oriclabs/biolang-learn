# The course's own code, episode "Introduction to R" (01-r-basics.Rmd), chunk by chunk.
# Two chunks that the course runs to show an error (mode(pilot) and class(pilot) before
# pilot exists) are left out. print() shows what the course's console shows.
# Create objects.
first_value <- 1
human_chr_number <- 23
gene_name <- 'pten'
ensemble_url <- 'ftp://ftp.ensemblgenomes.org/pub/bacteria/release-39/fasta/bacteria_5_collection/escherichia_coli_b_str_rel606/'
human_diploid_chr_num <-  2 * human_chr_number
print(human_diploid_chr_num)
gene_name <- 'tp53'
rm(gene_name)
# Find the type of an object.
chromosome_name <- 'chr02'
od_600_value <- 0.47
chr_position <- '1001701'
spock <- TRUE
print(c(mode(chromosome_name), mode(od_600_value), mode(chr_position), mode(spock)))
print(c(class(chromosome_name), class(od_600_value), class(chr_position), class(spock)))
pilot <- "Earhart"
print(mode(pilot))
print(typeof(pilot))
# Do arithmetic.
print((1 + (5 ** 0.5)) / 2)
human_chr_number <- 23
print(human_chr_number * 2)
print(round((1 + sqrt(5)) / 2, digits = 3))
# Make vectors.
snp_genes <- c("OXTR", "ACTN3", "AR", "OPRM1")
print(mode(snp_genes))
print(length(snp_genes))
str(snp_genes)
snps <- c("rs53576", "rs1815739", "rs6152", "rs1799971")
snp_chromosomes <- c("3", "11", "X", "6")
snp_positions <- c(8762685, 66560624, 67545785, 154039662)
# Pick values by their position.
print(snps[3])
print(snps[1:3])
print(snps[c(1, 3, 4)])
print(snps[c(1:3, 4)])
# Add and remove values.
snp_genes <- c(snp_genes, "CYP1A1", "APOA5")
print(snp_genes)
print(snp_genes[-6])
snp_genes <- snp_genes[-6]
print(snp_genes)
snp_genes[7] <- "APOA5"
print(snp_genes)
# Pick values by a test.
print(snp_positions[snp_positions > 100000000])
print(snp_positions > 100000000)
print(snp_positions[c(FALSE, FALSE, FALSE, TRUE)])
print(which(snp_positions > 100000000))
snp_marker_cutoff <- 100000000
print(snp_positions[snp_positions > snp_marker_cutoff])
# Find missing values and members.
print(is.na(snp_genes))
print(c("ACTN3","APOA5", "actn3") %in% snp_genes)
print(c(mode(snps), mode(snp_chromosomes), mode(snp_positions)))
# Grow the vectors together.
snps <- c(snps, "rs662799")
print(snps)
snp_chromosomes <- c(snp_chromosomes, "11")
print(snp_chromosomes)
snp_positions <- c(snp_positions, 116792991)
print(snp_positions)
snp_genes <- snp_genes[-5]
snp_genes <- c(snp_genes, NA, NA)
print(snp_genes)
combined <- c(snp_genes[1], snps[1], snp_chromosomes[1], snp_positions[1])
print(combined)
print(typeof(combined))
# Keep related vectors together.
snp_data <- list(genes = snp_genes,
                 refference_snp = snps,
                 chromosome = snp_chromosomes,
                 position = snp_positions)
str(snp_data)
print(snp_data$position)
print(snp_data$position[1])
