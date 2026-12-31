# The lesson in R, written by us: a first genome-wide association study, in base R, and plots of ggplot2.
# Run from the lesson's folder, with data/ beside it.
suppressPackageStartupMessages(library(ggplot2))
draw <- function(plot, file, width = 4.8, height = 3.4) {
  if (endsWith(file, ".png")) png(file, width = width, height = height, units = "in", res = 200) else svg(file, width = width, height = height)
  print(plot)
  invisible(dev.off())
}

# Keep the people with good data
lines <- read.table(gzfile("data/1kg.vcf.bgz"), sep = "\t", comment.char = "", skip = 109, header = TRUE, check.names = FALSE, colClasses = "character")
variants <- data.frame(chrom = lines[[1]], pos = as.integer(lines$POS), ref = lines$REF, alt = lines$ALT, info = lines$INFO)
variants$variant <- with(variants, paste(chrom, pos, ref, alt, sep = ":"))
cells <- as.matrix(lines[, -(1:9)])
# The parts of "0/0:4,0:4:12:0,12,147": genotype, reads of each allele, depth, quality.
part <- function(pattern) suppressWarnings(matrix(as.numeric(sub(pattern, "\\1", cells)), nrow(cells), dimnames = dimnames(cells)))
called <- substr(cells, 1, 3)
genotype <- matrix(c("0/0" = 0, "0/1" = 1, "1/0" = 1, "1/1" = 2)[called], nrow(cells), dimnames = dimnames(cells))
reference <- part("^[^:]*:([0-9]+),.*")
other <- part("^[^:]*:[0-9]+,([0-9]+):.*")
depth <- part("^[^:]*:[^:]*:([0-9]+):.*")
quality <- part("^[^:]*:[^:]*:[^:]*:([0-9]+):.*")
everyone <- read.delim("data/1kg_annotations.txt")
people <- everyone[match(colnames(cells), everyone$Sample), ]
calls <- colMeans(!is.na(genotype))
depths <- colMeans(depth, na.rm = TRUE)
kept <- depths >= 4 & calls >= 0.97

# Does each genotype fit its reads?
share <- other / (reference + other)
fits <- (genotype == 0 & share <= 0.1) | (genotype == 1 & share >= 0.25 & share <= 0.75) | (genotype == 2 & share >= 0.9)
wrong <- (!fits | (reference + other == 0 & !is.na(genotype)))[, kept]
wrong[is.na(wrong) & (reference + other == 0)[, kept]] <- TRUE
before <- genotype[, kept]
after <- before
after[is.na(wrong) | wrong] <- NA
cat(sprintf("%.2f%% of the genotypes do not fit their reads\n", 100 * sum(wrong, na.rm = TRUE) / length(wrong)))
kinds <- function(g) c(sum(g == 0, na.rm = TRUE), sum(g == 1, na.rm = TRUE), sum(g == 2, na.rm = TRUE), sum(is.na(g)))
write.csv(data.frame(genotype = c("two reference alleles", "one of each", "two alternate alleles", "missing"), before = kinds(before), after = kinds(after)), "genotypes.csv", row.names = FALSE)

# Which variants are usable?
# The exact test of Hardy-Weinberg equilibrium with the mid-p correction, from all possible numbers of heterozygotes.
exact <- function(rr, het, aa) {
  n <- rr + het + aa
  rare <- 2 * min(rr, aa) + het
  h <- seq(rare %% 2, rare, 2)
  x <- h * log(2) - lfactorial(h) - lfactorial((rare - h) / 2) - lfactorial(n - h - (rare - h) / 2)
  p <- exp(x - max(x)) / sum(exp(x - max(x)))
  own <- p[h == het]
  same <- abs(p - own) <= own * 1e-9
  sum(p[p < own & !same]) + sum(p[same]) / 2
}
frequency <- rowMeans(after, na.rm = TRUE) / 2
balance <- mapply(exact, rowSums(after == 0, na.rm = TRUE), rowSums(after == 1, na.rm = TRUE), rowSums(after == 2, na.rm = TRUE))
common <- frequency > 0.01
usable <- common & balance > 1e-6
genotypes <- after[usable, ]
variants <- variants[usable, ]
people <- people[kept, ]
write.csv(data.frame(rule = c("all variants", "alternate allele above 1%", "and in balance"), variants = c(nrow(after), sum(common, na.rm = TRUE), sum(usable, na.rm = TRUE))), "filters.csv", row.names = FALSE)

# Does a variant go with coffee?
# A linear model for each variant; a missing genotype gets the mean of the others.
scan <- function(covariates = NULL) {
  X <- cbind(rep(1, nrow(people)), covariates)
  rows <- apply(genotypes, 1, function(g) {
    g[is.na(g)] <- mean(g, na.rm = TRUE)
    if (sd(g) == 0) return(rep(NA_real_, 4))
    summary(lm(people$CaffeineConsumption ~ 0 + g + X))$coefficients["g", ]
  })
  t <- data.frame(variants[, c("variant", "chrom", "pos")], beta = rows[1, ], std_error = rows[2, ], t = rows[3, ], p_value = rows[4, ])
  t[!is.na(t$p_value), ]
}
inflation <- function(p) median(qchisq(p, 1, lower.tail = FALSE)) / qchisq(0.5, 1)
best_of <- function(t) head(t[order(t$p_value), c("variant", "beta", "std_error", "t", "p_value")], 10)
manhattan <- function(t) {
  ends <- c(0, cumsum(tapply(as.numeric(t$pos), factor(t$chrom, unique(t$chrom)), max)))
  t$at <- t$pos + ends[match(t$chrom, unique(t$chrom))]
  ggplot(t, aes(at, -log10(p_value), colour = factor(match(chrom, unique(chrom)) %% 2))) + geom_point(size = 0.6) +
    geom_hline(yintercept = -log10(5e-8), linetype = "dashed") + scale_colour_manual(values = c("#4c72b0", "#dd8452"), guide = "none") +
    scale_x_continuous(breaks = (ends[-1] + head(ends, -1)) / 2, labels = unique(t$chrom)) + labs(x = "chromosome", y = "-log10 p")
}
qq <- function(p) {
  d <- data.frame(expected = -log10(seq_along(p) / (length(p) + 1)), observed = -log10(sort(p)))
  ggplot(d, aes(expected, observed)) + geom_abline(colour = "red") + geom_point(size = 0.8) + labs(x = "expected -log10 p", y = "observed -log10 p")
}
tested <- scan()
write.csv(best_of(tested), "best.csv", row.names = FALSE)
draw(manhattan(tested), "manhattan.png", 7, 3.4)

# Can the list be believed?
write.csv(data.frame(what = c("variants tested", "p below 5e-8", "p below 0.05", "inflation factor"), value = c(nrow(tested), sum(tested$p_value < 5e-8), sum(tested$p_value < 0.05), inflation(tested$p_value))), "scan.csv", row.names = FALSE)
draw(qq(tested$p_value), "qq.png", 3.8, 3.6)
