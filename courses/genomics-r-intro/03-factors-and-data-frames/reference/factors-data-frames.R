# The course's own code, episode "R Basics continued - factors and data frames"
# (03-basics-factors-dataframes.Rmd), chunk by chunk. Changes: the data is read from data/
# instead of the course's server; print() shows what the course's console shows; plots go to
# SVG files; the two tables are written with the columns the other programs write. The chunks
# that install packages or show an error on purpose are left out.
# Read the table of variant calls.
variants <- read.csv("data/combined_tidy_vcf.csv")
print(dim(variants))
print(summary(variants))
# Keep four columns.
subset <- data.frame(variants[, c(1:3, 6)])
str(subset)
alt_alleles <- subset$ALT
print(head(alt_alleles))
print(head(alt_alleles == "A"))
print(head(alt_alleles[alt_alleles == "A"]))
# Count the bases the SNPs change to.
snps <- c(alt_alleles[alt_alleles == "A"],
  alt_alleles[alt_alleles=="T"],
  alt_alleles[alt_alleles=="G"],
  alt_alleles[alt_alleles=="C"])
str(snps)
factor_snps <- factor(snps)
str(factor_snps)
print(summary(factor_snps))
svg("snps.svg", 7, 7)
plot(factor_snps)
invisible(dev.off())
ordered_factor_snps <- factor(factor_snps, levels = names(sort(table(factor_snps))))
svg("snps_ordered.svg", 7, 7)
plot(ordered_factor_snps)
invisible(dev.off())
# Pick values by row and column.
print(variants[1, 1])
print(variants[2, 4])
print(variants[801, 29])
print(head(variants[2, ]))
print(head(variants[-1, ]))
print(variants[1:4, 1])
print(variants[1:10, c("REF", "ALT")])
print(head(variants[, c("sample_id")]))
print(head(variants))
print(tail(variants))
print(head(variants$sample_id))
print(head(variants[variants$REF == "A", ]))
SRR2584863_variants <- variants[variants$sample_id == "SRR2584863", ]
print(dim(SRR2584863_variants))
print(summary(SRR2584863_variants))
# Change a value's type.
snp_chromosomes <- c('3', '11', 'X', '6')
print(typeof(snp_chromosomes))
snp_chromosomes_2 <- c(3, 11, 'X', 6)
print(typeof(snp_chromosomes_2))
print(snp_chromosomes_2[1])
snp_positions_2 <- c("8762685", "66560624", "67545785", "154039662")
print(typeof(snp_positions_2))
snp_positions_2 <- as.numeric(snp_positions_2)
print(typeof(snp_positions_2))
print(snp_positions_2[1])
snp_chromosomes_2 <- as.numeric(snp_chromosomes_2)
print(snp_chromosomes_2)
print(head(as.numeric(factor_snps)))
variants$REF <- as.character(variants$REF)
print(typeof(variants$REF))
# Sort the rows.
print(max(variants$DP))
sorted_by_DP <- variants[order(variants$DP), ]
print(head(sorted_by_DP$DP))
sorted_by_DP <- variants[order(variants$DP, decreasing = TRUE), ]
print(head(sorted_by_DP$DP))
# Rename a column and save.
colnames(variants)[colnames(variants) == "sample_id"] <- "strain"
print(colnames(variants))
write.csv(SRR2584863_variants[, c("POS", "sample_id", "REF", "ALT", "DP")],
  file = "SRR2584863_variants.csv", row.names = FALSE)
# Read the samples' spreadsheet.
Ecoli_metadata <- readxl::read_xlsx("data/Ecoli_metadata.xlsx")
print(head(Ecoli_metadata))
print(dim(Ecoli_metadata))
print(levels(as.factor(Ecoli_metadata$cit)))
print(table(as.factor(Ecoli_metadata$cit)))
print(Ecoli_metadata[7, 7])
print(median(Ecoli_metadata$genome_size))
colnames(Ecoli_metadata)[colnames(Ecoli_metadata) == "sample"] <- "sample_id"
Ecoli_metadata$genome_size_bp <- Ecoli_metadata$genome_size * 1000000
write.csv(Ecoli_metadata[, c("sample_id", "generation", "cit", "genome_size_bp")],
  file = "exercise_solution.csv", row.names = FALSE)
