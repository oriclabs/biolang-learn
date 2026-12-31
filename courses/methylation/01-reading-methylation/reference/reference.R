# The lesson in R, written by us: reading calls of methylation, in base R, and plots of ggplot2.
# Run from the lesson's folder, with data/ beside it.
suppressPackageStartupMessages(library(ggplot2))
draw <- function(plot, file, width = 4.8, height = 3.4) {
  svg(file, width = width, height = height)
  print(plot)
  invisible(dev.off())
}

# What is in a file of calls?
read_calls <- function(name, least) {
  d <- read.delim(file.path("data", paste0(name, ".myCpG.txt")))
  d <- d[d$coverage >= least, ]
  d$cs <- floor(d$coverage * d$freqC / 100 + 0.5)
  d$ts <- floor(d$coverage * d$freqT / 100 + 0.5)
  d
}
names <- c("test1", "test2", "control1", "control2")
print(head(read.delim("data/test1.myCpG.txt"), 5))
samples <- setNames(lapply(names, read_calls, least = 10), names)
write.csv(data.frame(sample = names, sites = sapply(samples, nrow), reads = sapply(samples, function(d) sum(d$coverage)), median_reads = sapply(samples, function(d) median(d$coverage))), "samples.csv", row.names = FALSE)

# How methylated are the sites?
shares <- lapply(samples, function(d) 100 * d$cs / d$coverage)
write.csv(do.call(rbind, lapply(names, function(n) {
  x <- shares[[n]]
  data.frame(sample = n, quarter = quantile(x, 0.25), median = median(x), mean = mean(x), three_quarters = quantile(x, 0.75), below_20 = 100 * mean(x < 20), above_80 = 100 * mean(x > 80))
})), "shares.csv", row.names = FALSE)
bins <- do.call(rbind, lapply(names, function(n) {
  counts <- table(factor(floor(pmin(shares[[n]], 99.999) / 5), 0:19))
  data.frame(bin = paste(n, 5 * 0:19), sample = n, share = 5 * 0:19 + 2.5, percent = 100 * c(counts) / length(shares[[n]]))
}))
write.csv(bins, "bins.csv", row.names = FALSE)
draw(ggplot(bins, aes(share, percent)) + geom_col() + facet_wrap(~factor(sample, names)) + labs(x = "methylated reads (%)", y = "sites (%)"), "shares.svg", height = 4)

# How often was each site read?
depth <- do.call(rbind, lapply(names, function(n) data.frame(sample = n, reads = log10(samples[[n]]$coverage))))
draw(ggplot(depth, aes(reads)) + geom_histogram(binwidth = 0.1) + facet_wrap(~factor(sample, names)) + labs(x = "log10 of reads", y = "sites"), "reads.svg", height = 4)

# Which sites do we drop?
write.csv(do.call(rbind, lapply(names, function(n) {
  coverage <- samples[[n]]$coverage
  limit <- quantile(coverage, 0.999)
  data.frame(sample = n, all = nrow(read_calls(n, 0)), ten_reads = length(coverage), limit = limit, kept = sum(coverage <= limit))
})), "kept.csv", row.names = FALSE)
