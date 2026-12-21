# Data wrangling: the course's table of variant calls, cut down to the columns and rows a
# question needs, given new columns, counted and summed up by sample, and reshaped.
# Three E. coli samples from a long-term evolution experiment, each called against the
# ancestor's genome. One row per variant of a sample.
library(biolang)
words <- function(x) paste(x, collapse = " ")

# Read the table.
# BioLang reads the CSV file; base R does the wrangling.
variants <- bl$read_csv("data/combined_tidy_vcf.csv")
cat(sprintf("rows %d columns %d\n", nrow(variants), ncol(variants)))
cat(sprintf("columns %s\n", words(colnames(variants))))

# Pick columns.
four <- variants[, c("sample_id", "REF", "ALT", "DP")]
cat(sprintf("four columns %s\n", words(colnames(four))))
cat(sprintf("without CHROM %d\n", ncol(variants[, colnames(variants) != "CHROM"])))
# dplyr's ends_with() and contains() ignore case: so does this test.
names <- colnames(variants)
cat(sprintf("ending in B %s\n", words(names[grepl("B$", toupper(names))])))
with_i <- c("POS", names[grepl("i", tolower(names)) & !(names %in% c("Indiv", "FILTER"))])
cat(sprintf("POS and the columns with an i %s\n", words(colnames(variants[, with_i]))))

# Pick rows.
first <- variants[variants$sample_id == "SRR2584863", ]
cat(sprintf("SRR2584863 %d\n", nrow(first)))
cat(sprintf("REF T or G %d\n", sum(variants$REF %in% c("T", "G"))))
cat(sprintf("indels %d\n", sum(variants$INDEL)))
cat(sprintf("IDV given %d\n", sum(!is.na(variants$IDV))))
cat(sprintf("QUAL >= 100 %d\n", sum(variants$QUAL >= 100)))
cat(sprintf("SRR2584863 with QUAL >= 100 %d\n", sum(first$QUAL >= 100)))
cat(sprintf("SRR2584863 with MQ >= 50 or QUAL >= 100 %d\n", sum(first$MQ >= 50 | first$QUAL >= 100)))
cat(sprintf("SNPs from 1 to 2 Mb with QUAL > 200 %d\n",
  sum(variants$POS >= 1e6 & variants$POS <= 2e6 & variants$QUAL > 200 & !variants$INDEL)))

# Chain the steps with pipes.
# R's own pipe |> chains the steps where dplyr uses %>%.
SRR2584863_variants <- variants |> subset(sample_id == "SRR2584863", select = c(REF, ALT, DP))
cat(sprintf("SRR2584863 rows %d columns %s\n", nrow(SRR2584863_variants), words(colnames(SRR2584863_variants))))
cat(sprintf("first six DP %s\n", words(SRR2584863_variants$DP[1:6])))
cat(sprintf("rows 10 to 25 DP %s\n", words(SRR2584863_variants$DP[10:25])))
deep <- variants |> subset(sample_id == "SRR2584863" & DP >= 10)
deep <- deep[5:11, c("sample_id", "DP", "REF", "ALT", "POS")]
cat(sprintf("deep rows 5 to 11 positions %s\n", words(format(deep$POS, scientific = FALSE, trim = TRUE))))

# Add a column.
# QUAL is PHRED-scaled: the chance that the site does not vary is 10^(-QUAL/10).
sure <- transform(variants, POLPROB = 1 - 10 ^ -(QUAL / 10))[, c("sample_id", "POS", "QUAL", "POLPROB")]
least <- sure[which.min(sure$POLPROB), ]
cat(sprintf("columns %s; least sure QUAL %s POLPROB %.4f\n", words(colnames(sure)), format(least$QUAL, digits = 15), least$POLPROB))

# Count and sum up groups.
per_sample <- table(variants$sample_id)
cat(sprintf("per sample %s\n", paste(names(per_sample), as.integer(per_sample), collapse = ", ")))
indel_counts <- table(variants$INDEL)
cat(sprintf("INDEL %s\n", paste(tolower(names(indel_counts)), as.integer(indel_counts), collapse = ", ")))
ids <- sort(unique(variants$sample_id))
depth <- data.frame(sample_id = ids,
  mean_DP = sapply(ids, function(i) mean(variants$DP[variants$sample_id == i])),
  median_DP = sapply(ids, function(i) median(variants$DP[variants$sample_id == i])),
  min_DP = sapply(ids, function(i) min(variants$DP[variants$sample_id == i])),
  max_DP = sapply(ids, function(i) max(variants$DP[variants$sample_id == i])))
for (i in seq_len(nrow(depth))) cat(sprintf("%s mean %.2f median %.1f min %d max %d\n", depth$sample_id[i],
  depth$mean_DP[i], depth$median_DP[i], as.integer(depth$min_DP[i]), as.integer(depth$max_DP[i])))
write.csv(depth, "depth.csv", row.names = FALSE)

# Reshape the table between long and wide.
long <- aggregate(DP ~ sample_id + CHROM, data = variants, FUN = mean)
names(long)[names(long) == "DP"] <- "mean_DP"
variants_wide <- reshape(long, idvar = "CHROM", timevar = "sample_id", direction = "wide")
names(variants_wide) <- sub("^mean_DP\\.", "", names(variants_wide))
variants_wide <- variants_wide[, c("CHROM", "SRR2584863", "SRR2584866", "SRR2589044")]
cat(sprintf("wide %s\n", words(colnames(variants_wide))))
write.csv(variants_wide, "variants_wide.csv", row.names = FALSE)
samples <- c("SRR2584863", "SRR2584866", "SRR2589044")
back <- data.frame(CHROM = variants_wide$CHROM, sample_id = samples, mean_DP = unlist(variants_wide[1, samples]))
cat(sprintf("long again %d rows: %s\n", nrow(back), paste(sprintf("%s %.2f", back$sample_id, back$mean_DP), collapse = ", ")))
cat("saved depth.csv variants_wide.csv\n")
