# Factors and data frames: the course's table of variant calls, read, summed up, cut into
# pieces and sorted, and the spreadsheet that describes the samples.
# Three E. coli samples from a long-term evolution experiment, each called against the
# ancestor's genome. One row per variant of a sample.
library(biolang)
words <- function(x) paste(x, collapse = " ")

# Read the table of variant calls.
variants <- read.csv("data/combined_tidy_vcf.csv")
cat(sprintf("dim %d %d\n", nrow(variants), ncol(variants)))
# R's summary() gives each column's smallest, middle, mean and largest value.
for (col in c("POS", "QUAL", "DP")) {
  s <- variants[[col]]
  cat(sprintf("%s min %.3f median %.3f mean %.3f max %.3f\n", col, min(s), median(s), mean(s), max(s)))
}

# Keep four columns.
# R's variants[, c(1:3, 6)] keeps the 1st to 3rd and the 6th column.
subset <- data.frame(variants[, c(1:3, 6)])
cat(sprintf("subset %s\n", words(colnames(subset))))
alt_alleles <- subset$ALT
cat(sprintf("first ALT %s\n", words(head(alt_alleles))))

# Count the bases the SNPs change to.
# R makes the one-letter ALTs a factor: its levels are the bases, in alphabetical order.
snps <- c(alt_alleles[alt_alleles == "A"], alt_alleles[alt_alleles == "T"],
  alt_alleles[alt_alleles == "G"], alt_alleles[alt_alleles == "C"])
factor_snps <- factor(snps)
counts <- summary(factor_snps)
cat(sprintf("levels %s counts %s\n", words(levels(factor_snps)), words(counts)))
# plot() of a factor draws one bar for each level.
bars <- function(order) bl$layered_plot(data.frame(ALT = snps), list(
  x = "ALT", x_levels = order, theme = "base", width = 504L, height = 504L,
  xlabel = "", ylabel = "", legend = FALSE, layers = list(list(geom = "bar"))))
invisible(bl$save_svg(bars(levels(factor_snps)), "snps.svg"))
# Levels in the order of their counts, from the rarest base to the commonest.
ordered_factor_snps <- factor(factor_snps, levels = names(sort(table(factor_snps))))
invisible(bl$save_svg(bars(levels(ordered_factor_snps)), "snps_ordered.svg"))
cat(sprintf("ordered levels %s\n", words(levels(ordered_factor_snps))))

# Pick values by row and column.
# R counts rows and columns from 1.
na <- function(x) ifelse(is.na(x), "NA", as.character(x))
cat(sprintf("[1, 1] %s\n", variants[1, 1]))
cat(sprintf("[2, 4] %s\n", na(variants[2, 4])))
cat(sprintf("[801, 29] %s\n", variants[801, 29]))
cat(sprintf("first four sample_id %s\n", words(variants[1:4, 1])))
ten <- variants[1:10, c("REF", "ALT")]
cat(sprintf("first ten REF>ALT %s\n", words(paste0(ten$REF, ">", ten$ALT))))
ref_a <- variants[variants$REF == "A", ]
cat(sprintf("REF A rows %d, first positions %s\n", nrow(ref_a), words(head(ref_a$POS))))
SRR2584863_variants <- variants[variants$sample_id == "SRR2584863", ]
cat(sprintf("SRR2584863 dim %d %d\n", nrow(SRR2584863_variants), ncol(SRR2584863_variants)))

# Change a value's type.
# A list of text stays text until it is turned into numbers; "X" is not a number.
snp_chromosomes_2 <- c(3, 11, 'X', 6)
as_numbers <- suppressWarnings(as.numeric(snp_chromosomes_2))
cat(sprintf("as numbers %s\n", words(na(as_numbers))))
snp_positions_2 <- as.numeric(c("8762685", "66560624", "67545785", "154039662"))
cat(sprintf("positions as numbers %s\n", words(format(snp_positions_2, scientific = FALSE, trim = TRUE))))
# R's as.numeric() of a factor gives each value's level number, counted from 1.
cat(sprintf("level numbers %s\n", words(head(as.numeric(factor_snps)))))

# Sort the rows.
cat(sprintf("max DP %d\n", max(variants$DP)))
sorted_by_DP <- variants[order(variants$DP), ]
cat(sprintf("lowest DP %s\n", words(head(sorted_by_DP$DP))))
sorted_by_DP <- variants[order(variants$DP, decreasing = TRUE), ]
cat(sprintf("highest DP %s\n", words(head(sorted_by_DP$DP))))

# Rename a column and save.
renamed <- variants
colnames(renamed)[colnames(renamed) == "sample_id"] <- "strain"
cat(sprintf("first columns %s\n", words(colnames(renamed)[1:3])))
write.csv(SRR2584863_variants[, c("POS", "sample_id", "REF", "ALT", "DP")], "SRR2584863_variants.csv", row.names = FALSE)

# Read the samples' spreadsheet.
# BioLang reads the workbook, so R needs no Excel reader of its own.
Ecoli_metadata <- bl$read_excel("data/Ecoli_metadata.xlsx")
cat(sprintf("metadata dim %d %d\n", nrow(Ecoli_metadata), ncol(Ecoli_metadata)))
cit <- table(as.factor(Ecoli_metadata$cit))
cat(sprintf("cit levels %s counts %s\n", words(names(cit)), words(as.integer(cit))))
cat(sprintf("[7, 7] %s\n", Ecoli_metadata[7, 7]))
cat(sprintf("median genome_size %s\n", median(Ecoli_metadata$genome_size)))
colnames(Ecoli_metadata)[colnames(Ecoli_metadata) == "sample"] <- "sample_id"
Ecoli_metadata$genome_size_bp <- round(Ecoli_metadata$genome_size * 1000000)
write.csv(Ecoli_metadata[, c("sample_id", "generation", "cit", "genome_size_bp")], "exercise_solution.csv", row.names = FALSE)
cat("saved SRR2584863_variants.csv exercise_solution.csv snps.svg snps_ordered.svg\n")
