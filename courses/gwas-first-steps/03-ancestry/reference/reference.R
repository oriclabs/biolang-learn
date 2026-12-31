# The lesson in R, written by us: ancestry, and the study done right, in base R, and plots of ggplot2.
# Run from the lesson's folder, with data/ beside it.
suppressPackageStartupMessages(library(ggplot2))
draw <- function(plot, file, width = 4.8, height = 3.4) {
  if (endsWith(file, ".png")) png(file, width = width, height = height, units = "in", res = 200) else svg(file, width = width, height = height)
  print(plot)
  invisible(dev.off())
}

# Repeat the checks of lesson 2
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
share <- other / (reference + other)
fits <- (genotype == 0 & share <= 0.1) | (genotype == 1 & share >= 0.25 & share <= 0.75) | (genotype == 2 & share >= 0.9)
wrong <- (!fits | (reference + other == 0 & !is.na(genotype)))[, kept]
wrong[is.na(wrong) & (reference + other == 0)[, kept]] <- TRUE
before <- genotype[, kept]
after <- before
after[is.na(wrong) | wrong] <- NA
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

# What do the genotypes say about ancestry?
middle <- rowMeans(genotypes, na.rm = TRUE)
varies <- middle > 0 & middle < 2
z <- ((genotypes - middle) / sqrt(middle * (1 - middle / 2) * sum(varies)))[varies, ]
z[is.na(z)] <- 0
parts <- svd(t(z), nu = 10, nv = 0)
scores <- parts$u %*% diag(parts$d[1:10])
# The sign of a component is arbitrary.
scores <- scores
write.csv(data.frame(component = 1:10, eigenvalue = parts$d[1:10]^2), "components.csv", row.names = FALSE)
draw(ggplot(data.frame(pc1 = scores[, 1], pc2 = scores[, 2], place = people$SuperPopulation), aes(pc1, pc2, colour = place)) + geom_point() + labs(x = "component 1", y = "component 2"), "ancestry.svg")
places <- c("AFR", "AMR", "EAS", "EUR", "SAS")
write.csv(data.frame(place = places, people = c(table(people$SuperPopulation)[places]), coffee = c(tapply(people$CaffeineConsumption, people$SuperPopulation, mean)[places])), "coffee.csv", row.names = FALSE)

# Test again, with ancestry in the model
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
first <- scan()
second <- scan(cbind(people$isFemale == "true", scores[, 1:3]))
write.csv(best_of(second), "best.csv", row.names = FALSE)
write.csv(data.frame(model = c("genotype alone", "with sex and three components"), below_5e_8 = c(sum(first$p_value < 5e-8), sum(second$p_value < 5e-8)), below_0_05 = c(sum(first$p_value < 0.05), sum(second$p_value < 0.05)),
  inflation = c(inflation(first$p_value), inflation(second$p_value))), "models.csv", row.names = FALSE)
draw(qq(second$p_value), "qq.png", 3.8, 3.6)
draw(manhattan(second), "manhattan.png", 7, 3.4)

# What is behind the best variant?
name <- best_of(second)$variant[1]
g <- genotypes[match(name, variants$variant), ]
lead <- data.frame(genotype = factor(g), coffee = people$CaffeineConsumption)[!is.na(g), ]
write.csv(data.frame(alternate = levels(lead$genotype), people = c(table(lead$genotype)), coffee = c(tapply(lead$coffee, lead$genotype, mean))), "lead.csv", row.names = FALSE)
draw(ggplot(lead, aes(genotype, coffee)) + geom_boxplot() + labs(x = paste("alternate alleles of", name)), "lead.svg")

# Count by people and by variants
mixed <- do.call(rbind, lapply(places, function(n) {
  het <- rowSums(genotypes[, people$SuperPopulation == n] == 1, na.rm = TRUE)
  sums <- tapply(het, factor(variants$chrom, unique(variants$chrom)), sum)
  data.frame(group = paste0(n, ":", names(sums)), place = n, chromosome = names(sums), mixed = c(sums))
}))
write.csv(mixed, "mixed.csv", row.names = FALSE)
published <- as.numeric(sub(".*;AF=([^;,]+).*", "\\1", variants$info))
bin <- cut(published, c(0, 0.01, 0.05, 2), c("below 1%", "1% to 5%", "above 5%"), right = FALSE)
purple <- people$PurpleHair == "true"
quality <- quality[usable, kept]
depth <- depth[usable, kept]
quality[is.na(genotypes)] <- NA
depth[is.na(genotypes)] <- NA
bins <- expand.grid(hair = c(FALSE, TRUE), bin = levels(bin))
write.csv(data.frame(group = paste0(bins$bin, ", ", ifelse(bins$hair, "purple hair", "other hair")),
  quality = mapply(function(h, b) mean(quality[bin == b, purple == h], na.rm = TRUE), bins$hair, bins$bin),
  depth = mapply(function(h, b) mean(depth[bin == b, purple == h], na.rm = TRUE), bins$hair, bins$bin)), "bins.csv", row.names = FALSE)
