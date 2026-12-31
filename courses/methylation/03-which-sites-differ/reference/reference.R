# The lesson in R, written by us: a test for each site, in base R, and plots of ggplot2.
# Run from the lesson's folder, with data/ beside it.
suppressPackageStartupMessages(library(ggplot2))
draw <- function(plot, file, width = 4.8, height = 3.4) {
  svg(file, width = width, height = height)
  print(plot)
  invisible(dev.off())
}
read_calls <- function(name, least) {
  d <- read.delim(file.path("data", paste0(name, ".myCpG.txt")))
  d <- d[d$coverage >= least, ]
  d$cs <- floor(d$coverage * d$freqC / 100 + 0.5)
  d$ts <- floor(d$coverage * d$freqT / 100 + 0.5)
  d
}
names <- c("test1", "test2", "control1", "control2")
samples <- lapply(names, read_calls, least = 10)
key <- function(d) paste0(d$chrBase, d$strand)
keys <- Reduce(intersect, lapply(samples, key))
keys <- keys[order(as.numeric(sub("chr21\\.([0-9]+).", "\\1", keys)))]
cs <- sapply(samples, function(d) d$cs[match(keys, key(d))])
ts <- sapply(samples, function(d) d$ts[match(keys, key(d))])
base <- samples[[1]]$base[match(keys, key(samples[[1]]))]

# Test one site
group <- c(1, 1, 0, 0)
test_site <- function(cs, ts) {
  model <- suppressWarnings(glm(cbind(cs, ts) ~ group, family = binomial))
  chi2 <- max(model$null.deviance - model$deviance, 0)
  c(difference = 100 * (sum(cs[1:2]) / sum(cs[1:2] + ts[1:2]) - sum(cs[3:4]) / sum(cs[3:4] + ts[3:4])), chi2 = chi2, p = pchisq(chi2, 1, lower.tail = FALSE))
}
print(test_site(cs[5, ], ts[5, ]))

# Test all sites
results <- data.frame(site = keys, base = base, t(sapply(seq_along(keys), function(i) test_site(cs[i, ], ts[i, ]))))
unchanged <- 0.592173
results$q <- p.adjust(results$p, "BH") * unchanged
write.csv(head(results[order(results$p), c("site", "difference", "p", "q")], 20), "best.csv", row.names = FALSE)
by_rule <- function(label, q) data.frame(rule = label, more = sum(q < 0.01 & results$difference >= 25), less = sum(q < 0.01 & results$difference <= -25))
write.csv(rbind(by_rule("p below 0.01", results$p), by_rule("adjusted p below 0.01", p.adjust(results$p, "BH")), by_rule("q below 0.01, as in the guide", results$q)), "rules.csv", row.names = FALSE)
results$kind <- with(results, ifelse(q < 0.01 & difference >= 25, "more", ifelse(q < 0.01 & difference <= -25, "less", "neither")))
draw(ggplot(results, aes(difference, -log10(pmax(q, 1e-60)), colour = kind)) + geom_point() + scale_colour_manual(values = c(less = "#4c72b0", more = "#c44e52", neither = "#999999")) +
  labs(x = "difference in methylation (%)", y = "-log10 q"), "volcano.svg")

# Do the replicates agree?
scatter <- sapply(seq_along(keys), function(i) {
  model <- suppressWarnings(glm(cbind(cs[i, ], ts[i, ]) ~ group, family = binomial))
  sum(residuals(model, "pearson")^2) / 2
})
write.csv(data.frame(what = c("sites", "scatter above 1", "scatter above 4", "median scatter"), value = c(length(scatter), sum(scatter > 1), sum(scatter > 4), median(scatter))), "agreement.csv", row.names = FALSE)
strict <- pf(results$chi2 / pmax(scatter, 1), 1, 2, lower.tail = FALSE)
write.csv(data.frame(rule = c("p below 0.01 without a correction", "p below 0.01 with the scatter of replicates"), sites = c(sum(results$p < 0.01), sum(strict < 0.01))), "strict.csv", row.names = FALSE)

# Look at windows instead of sites
windows <- function(name) {
  d <- read_calls(name, 3)
  start <- (d$base - 1) %/% 1000 * 1000 + 1
  t <- data.frame(start = sort(unique(start)), sites = c(table(start)), reads = c(tapply(d$coverage, start, sum)), cs = c(tapply(d$cs, start, sum)), ts = c(tapply(d$ts, start, sum)))
  t[t$sites >= 10, ]
}
tables <- lapply(names, windows)
write.csv(data.frame(sample = names, windows = sapply(tables, nrow), sites = sapply(tables, function(t) sum(t$sites)), share = sapply(tables, function(t) 100 * sum(t$cs) / sum(t$cs + t$ts))), "windows.csv", row.names = FALSE)
all_four <- Reduce(intersect, lapply(tables, function(t) t$start))
tested <- t(sapply(all_four, function(s) test_site(sapply(tables, function(t) t$cs[t$start == s]), sapply(tables, function(t) t$ts[t$start == s]))))
write.csv(data.frame(start = all_four, difference = tested[, "difference"], p = tested[, "p"]), "window-tests.csv", row.names = FALSE)
