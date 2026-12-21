# Manipulating and analysing data: the RNA-seq table of mouse genes, cut down to the columns
# and rows wanted, summarised by group, pivoted wide and long, and joined to gene descriptions,
# as the course's dplyr and tidyr episode does it.
# Expression of 1,474 genes in 22 samples of mouse cerebellum and spinal cord, after
# influenza infection (Blackmore and others, 2017). One row per gene and sample.
library(biolang)
words <- function(x) paste(x, collapse = " ")
# Groups sort as text, byte by byte, as dplyr's group_by() does.
by_groups <- function(t, cols, f) {
  key <- do.call(paste, t[cols])
  keys <- sort(unique(key), method = "radix")
  do.call(rbind, lapply(keys, function(k) f(t[key == k, , drop = FALSE])))
}
# pivot_wider: one row per index value, one column per name, both in order of appearance.
wider <- function(t, names_from, values_from, index = "gene") {
  rows <- unique(t[[index]]); cols <- unique(t[[names_from]])
  out <- data.frame(rows, check.names = FALSE); names(out) <- index
  for (c in cols) {
    part <- t[t[[names_from]] == c, ]
    out[[c]] <- part[[values_from]][match(rows, part[[index]])]
  }
  out
}
# pivot_longer: each row's columns in turn, row by row.
longer <- function(t, cols, names_to, values_to) {
  keep <- setdiff(names(t), cols)
  out <- t[rep(seq_len(nrow(t)), each = length(cols)), keep, drop = FALSE]
  out[[names_to]] <- rep(cols, nrow(t))
  out[[values_to]] <- as.vector(t(as.matrix(t[cols])))
  out
}

# Read the table.
# BioLang reads the CSV file; base R does the rest.
rna <- bl$read_csv("data/rnaseq.csv")
cat(sprintf("rna %d rows, %d columns\n", nrow(rna), ncol(rna)))

# Pick columns.
cat(sprintf("gene, sample, tissue, expression: %d columns\n", ncol(rna[, c("gene", "sample", "tissue", "expression")])))
cat(sprintf("without tissue and organism: %d columns\n", ncol(rna[, !(names(rna) %in% c("tissue", "organism"))])))

# Pick rows.
cat(sprintf("male rows %d\n", sum(rna$sex == "Male")))
cat(sprintf("male and not infected %d\n", sum(rna$sex == "Male" & rna$infection == "NonInfected")))
genes <- rna[, c("gene", "hsapiens_homolog_associated_gene_name")]
no_human <- genes[is.na(genes$hsapiens_homolog_associated_gene_name), ]
cat(sprintf("no human gene named %d, named %d\n", nrow(no_human), nrow(genes) - nrow(no_human)))

# Join steps with pipes.
rna3 <- rna[rna$sex == "Male", ] |> subset(select = c(gene, sample, tissue, expression))
cat(sprintf("rna3 %d rows, %d columns\n", nrow(rna3), ncol(rna3)))
high <- subset(rna, expression > 50000 & sex == "Female" & time == 0, select = c(gene, sample, time, expression, age))
cat(sprintf("above 50000 in females on day 0: %d rows; genes %s\n", nrow(high), words(unique(high$gene))))

# Make new columns.
hours <- transform(rna, time_hours = time * 24L)
hours <- transform(hours, time_mn = time_hours * 60L)[, c("time", "time_hours", "time_mn")]
cat(sprintf("first row: day %d, %d hours, %d minutes\n", hours$time[1], hours$time_hours[1], hours$time_mn[1]))
sex_genes <- transform(rna, expression = log(expression))[, c("gene", "chromosome_name", "phenotype_description", "sample", "expression")]
sex_genes <- sex_genes[sex_genes$chromosome_name %in% c("X", "Y") & !is.na(sex_genes$phenotype_description) & sex_genes$expression > 5, ]
cat(sprintf("X or Y, described, log expression above 5: %d rows\n", nrow(sex_genes)))

# Summarise groups.
by_gene <- by_groups(rna, "gene", function(r) data.frame(gene = r$gene[1], mean_expression = mean(r$expression)))
cat(sprintf("by gene %d rows; first %s %.2f\n", nrow(by_gene), by_gene$gene[1], by_gene$mean_expression[1]))
by_sample <- by_groups(rna, "sample", function(r) data.frame(sample = r$sample[1], mean_expression = mean(r$expression)))
cat(sprintf("by sample %d rows; first %s %.2f\n", nrow(by_sample), by_sample$sample[1], by_sample$mean_expression[1]))
by_three <- aggregate(expression ~ gene + infection + time, data = rna, FUN = function(x) c(mean = mean(x), median = median(x)))
by_three <- by_three[order(by_three$gene, by_three$infection, by_three$time, method = "radix"), ]
cat(sprintf("by gene, infection and day %d rows; first %s %s %d mean %.2f median %.1f\n", nrow(by_three),
  by_three$gene[1], by_three$infection[1], by_three$time[1], by_three$expression[1, "mean"], by_three$expression[1, "median"]))
dok3 <- aggregate(expression ~ time, data = rna[rna$gene == "Dok3", ], FUN = mean)
names(dok3) <- c("time", "mean")
cat(sprintf("Dok3 by day %s\n", paste(sprintf("%d: %.1f", dok3$time, dok3$mean), collapse = ", ")))
write.csv(dok3, "dok3.csv", row.names = FALSE)

# Count.
infection <- table(rna$infection)
cat(sprintf("by infection %s\n", paste(names(infection), as.integer(infection), collapse = ", ")))
counts <- aggregate(gene ~ infection + time, data = rna, FUN = length)
names(counts)[3] <- "n"
counts <- counts[order(counts$infection, counts$time, method = "radix"), ]
counts <- counts[order(-counts$n, method = "radix"), c("time", "infection", "n")]
cat(sprintf("by infection and day %s\n", paste(counts$infection, counts$time, counts$n, collapse = ", ")))
write.csv(counts, "infection_counts.csv", row.names = FALSE)
cat(sprintf("rows per sample %s\n", words(unique(as.integer(table(rna$sample))))))
seq_depth <- aggregate(expression ~ sample, data = rna, FUN = sum)
names(seq_depth)[2] <- "seq_depth"
seq_depth <- seq_depth[order(-seq_depth$seq_depth), ]
cat(sprintf("deepest %s %d, shallowest %s %d\n", seq_depth$sample[1], seq_depth$seq_depth[1], seq_depth$sample[22], seq_depth$seq_depth[22]))
write.csv(seq_depth, "seq_depth.csv", row.names = FALSE)
biotypes <- as.data.frame(table(rna$gene_biotype[rna$sample == "GSM2545336"]), stringsAsFactors = FALSE)
names(biotypes) <- c("gene_biotype", "n")
biotypes <- biotypes[order(-biotypes$n, method = "radix"), ]
cat(sprintf("biotypes in GSM2545336 %d; most %s %d\n", nrow(biotypes), biotypes$gene_biotype[1], biotypes$n[1]))
write.csv(biotypes, "biotypes.csv", row.names = FALSE)
methylation <- aggregate(log(expression) ~ gene + time, data = rna[which(rna$phenotype_description == "abnormal DNA methylation"), ], FUN = mean)
methylation <- methylation[order(methylation$gene, methylation$time, method = "radix"), ]
cat(sprintf("abnormal DNA methylation genes by day %d rows; first %s %d %.3f\n", nrow(methylation), methylation$gene[1], methylation$time[1], methylation[1, 3]))

# Pivot wider.
rna_exp <- rna[, c("gene", "sample", "expression")]
rna_wide <- wider(rna_exp, "sample", "expression")
cat(sprintf("rna_wide %d rows, %d columns\n", nrow(rna_wide), ncol(rna_wide)))
three_genes <- c("Asl", "Apod", "Cyp2d22")
three_samples <- c("GSM2545336", "GSM2545337", "GSM2545338")
rna_with_missing_values <- rna_exp[rna_exp$gene %in% three_genes & rna_exp$sample %in% three_samples, ]
rna_with_missing_values <- rna_with_missing_values[order(rna_with_missing_values$sample, method = "radix"), ]
rna_with_missing_values <- rna_with_missing_values[!(rna_with_missing_values$gene == "Cyp2d22" & rna_with_missing_values$sample != "GSM2545338"), ]
cat(sprintf("with missing values %d rows\n", nrow(rna_with_missing_values)))
wide_with_nil <- wider(rna_with_missing_values, "sample", "expression")
cat(sprintf("wide %d rows, %d missing\n", nrow(wide_with_nil), sum(is.na(wide_with_nil[three_samples]))))
# values_fill = 0 in R: missing cells become 0.
filled <- wide_with_nil
filled[three_samples][is.na(filled[three_samples])] <- 0L
cat(sprintf("Cyp2d22 filled %s\n", words(unlist(filled[3, three_samples]))))
write.csv(filled, "wide_filled.csv", row.names = FALSE)

# Pivot longer.
samples <- setdiff(names(rna_wide), "gene")
rna_long <- longer(rna_wide, samples, "sample", "expression")
cat(sprintf("rna_long %d rows, %d columns\n", nrow(rna_long), ncol(rna_long)))
back <- longer(wide_with_nil, three_samples, "sample", "expression")
cat(sprintf("missing values back to long %d rows, %d missing\n", nrow(back), sum(is.na(back$expression))))
rna1 <- wider(transform(rna, mouse = as.character(mouse)), "mouse", "expression")
mice <- setdiff(names(rna1), "gene")
cat(sprintf("rna1 %d rows, %d columns; long again %d rows\n", nrow(rna1), ncol(rna1), nrow(longer(rna1, mice, "mouse_id", "counts"))))
sex_means <- aggregate(expression ~ sex + chromosome_name, data = rna[rna$chromosome_name %in% c("Y", "X"), ], FUN = mean)
sex_means <- sex_means[order(sex_means$sex, sex_means$chromosome_name, method = "radix"), ]
sex_chromosomes <- wider(sex_means, "sex", "expression", index = "chromosome_name")[, c("chromosome_name", "Female", "Male")]
cat(sprintf("mean on X: female %.2f male %.2f; on Y: female %.2f male %.2f\n",
  sex_chromosomes$Female[1], sex_chromosomes$Male[1], sex_chromosomes$Female[2], sex_chromosomes$Male[2]))
write.csv(sex_chromosomes, "sex_chromosomes.csv", row.names = FALSE)
cat(sprintf("long again %d rows\n", nrow(longer(sex_chromosomes, c("Female", "Male"), "gender", "mean"))))

# Compare the times.
time_means <- aggregate(expression ~ gene + time, data = rna, FUN = mean)
time_means <- time_means[order(time_means$gene, time_means$time, method = "radix"), ]
time_means$time <- paste0("time", time_means$time)
rna_time <- wider(time_means, "time", "expression")
cat(sprintf("rna_time %d rows, columns %s\n", nrow(rna_time), words(names(rna_time))))
fold <- transform(rna_time, time_8_vs_0 = time8 / time0, time_8_vs_4 = time8 / time4)
cat(sprintf("%s: day 8 / day 0 %.3f, day 8 / day 4 %.3f\n", fold$gene[1], fold$time_8_vs_0[1], fold$time_8_vs_4[1]))
fold_long <- longer(fold, c("time_8_vs_0", "time_8_vs_4"), "comparisons", "Fold_changes")
cat(sprintf("fold changes long %d rows\n", nrow(fold_long)))
write.csv(fold, "rna_time.csv", row.names = FALSE)

# Join tables.
rna_mini <- head(rna_exp, 10)
annot1 <- bl$read_csv("data/annot1.csv")
joined <- merge(rna_mini, annot1, by = "gene", all = TRUE, sort = FALSE)
cat(sprintf("rna_mini joined to annot1 %d rows, %d columns\n", nrow(joined), ncol(joined)))
write.csv(joined, "joined.csv", row.names = FALSE)
# annot2 names its gene column external_gene_name: join gene to it.
annot2 <- bl$read_csv("data/annot2.csv")
cat(sprintf("joined to annot2 %d rows\n", nrow(merge(rna_mini, annot2, by.x = "gene", by.y = "external_gene_name", all = TRUE))))
annot3 <- bl$read_csv("data/annot3.csv")
joined3 <- merge(rna_mini, annot3, by = "gene", all = TRUE)
cat(sprintf("joined to annot3 %d rows; only in annot3: %s\n", nrow(joined3), words(annot3$gene[!(annot3$gene %in% rna_mini$gene)])))

# Save the table.
write.csv(rna_wide, "rna_wide.csv", row.names = FALSE)
cat("saved dok3.csv infection_counts.csv seq_depth.csv biotypes.csv wide_filled.csv sex_chromosomes.csv rna_time.csv joined.csv rna_wide.csv\n")
