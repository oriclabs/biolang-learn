# The lesson in R, written by us: who is in the study and whose data can be trusted, in base R, and plots of ggplot2.
# Run from the lesson's folder, with data/ beside it.
suppressPackageStartupMessages(library(ggplot2))
draw <- function(plot, file, width = 4.8, height = 3.4) {
  if (endsWith(file, ".png")) png(file, width = width, height = height, units = "in", res = 200) else svg(file, width = width, height = height)
  print(plot)
  invisible(dev.off())
}

# What is in the file?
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
cat(nrow(variants), "variants,", ncol(cells), "people\n")
write.csv(data.frame(sample = colnames(cells), alternate = genotype[1, ], reference = reference[1, ], other = other[1, ], depth = depth[1, ], quality = quality[1, ])[1:5, ], "first.csv", row.names = FALSE)

# Who are these people?
names <- c("AFR", "AMR", "EAS", "EUR", "SAS")
write.csv(data.frame(place = names, all = c(table(everyone$SuperPopulation)[names]), here = c(table(people$SuperPopulation)[names])), "places.csv", row.names = FALSE)
summarise <- function(who, x) data.frame(people = who, n = length(x), mean = mean(x), sd = sqrt(mean((x - mean(x))^2)), min = min(x), max = max(x), sum = sum(x))
write.csv(rbind(summarise("all", everyone$CaffeineConsumption), summarise("with genotypes", people$CaffeineConsumption)), "coffee.csv", row.names = FALSE)

# Which letters change into which?
changes <- sort(table(paste0(variants$ref, ">", variants$alt)), decreasing = TRUE)
write.csv(data.frame(change = names(changes), variants = c(changes)), "changes.csv", row.names = FALSE)

# How deep was each genotype read?
counts <- data.frame(depth = 0:30, genotypes = c(table(factor(depth, 0:30))))
write.csv(counts, "depth.csv", row.names = FALSE)
draw(ggplot(counts, aes(depth, genotypes)) + geom_col() + labs(x = "reads (DP)"), "depth.svg")

# Whose data can be trusted?
calls <- colMeans(!is.na(genotype))
depths <- colMeans(depth, na.rm = TRUE)
kept <- depths >= 4 & calls >= 0.97
all <- data.frame(call_rate = calls, depth = depths, quality = colMeans(quality, na.rm = TRUE), kept = ifelse(kept, "yes", "no"))
write.csv(data.frame(measure = names(all)[1:3], t(sapply(all[1:3], function(x) setNames(quantile(x), c("least", "quarter", "median", "three_quarters", "most"))))), "spread.csv", row.names = FALSE)
draw(ggplot(all, aes(call_rate)) + geom_histogram(binwidth = 0.0025) + labs(x = "call rate", y = "people"), "call-rate.svg")
draw(ggplot(all, aes(quality)) + geom_histogram(binwidth = 2) + labs(x = "mean quality (GQ)", y = "people"), "quality.svg")
draw(ggplot(all, aes(depth, call_rate, colour = kept)) + geom_point() + geom_vline(xintercept = 4, linetype = "dashed") + geom_hline(yintercept = 0.97, linetype = "dashed") +
  scale_colour_manual(values = c("#c44e52", "#4c72b0")) + labs(x = "mean depth", y = "call rate"), "depth-and-calls.svg")
write.csv(data.frame(step = c("with genotypes", "depth of 4 or more", "and call rate of 0.97 or more"), people = c(length(kept), sum(depths >= 4), sum(kept))), "kept.csv", row.names = FALSE)
