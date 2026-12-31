# The lesson in R, written by us: base R and SummarizedExperiment, as in the course, and plots of ggplot2.
# Run from the lesson's folder, with data/ beside it.
suppressPackageStartupMessages(library(SummarizedExperiment))
suppressPackageStartupMessages(library(ggplot2))

draw <- function(plot, file, width = 4.8, height = 3.4) {
  if (endsWith(file, ".png")) png(file, width = width, height = height, units = "in", res = 200) else svg(file, width = width, height = height)
  print(plot)
  invisible(dev.off())
}

# Which measurements go together?
patients <- readRDS("data/prostate.rds")
print(head(patients, 3))
correlations <- cor(patients)
print(round(correlations, 2))
write.csv(data.frame(variable = rownames(correlations), correlations), "correlations.csv", row.names = FALSE)
png("pairs.png", width = 7.6, height = 7.6, units = "in", res = 200)
pairs(patients[c("lcavol", "lweight", "age", "lcp", "gleason", "pgg45", "lpsa")])
invisible(dev.off())

# Which of two like measurements counts?
fits <- lapply(c(age ~ gleason, age ~ pgg45, age ~ gleason + pgg45), lm, data = patients)
models <- do.call(rbind, Map(function(m, title) {
  s <- coef(summary(m))[-1, , drop = FALSE]
  data.frame(term = paste0(rownames(s), ", ", title), estimate = s[, 1], std_error = s[, 2], t = s[, 3], p = s[, 4])
}, fits, c("alone", "alone", "both")))
print(models, row.names = FALSE)
write.csv(models, "models.csv", row.names = FALSE)

# What if there are more columns than samples?
study <- readRDS("data/methylation.rds")
sites <- assay(study)
samples <- as.data.frame(colData(study))
age <- samples$Age
print(dim(sites))
wide <- data.frame(age = age, t(sites[1:36, ]))
share <- do.call(rbind, lapply(c(1, 5, 10, 15, 20, 25, 30, 35), function(k) {
  s <- summary(lm(age ~ ., data = wide[seq_len(k + 1)]))
  data.frame(sites = k, r_squared = s$r.squared, adjusted = s$adj.r.squared)
}))
print(share)
write.csv(share, "share.csv", row.names = FALSE)
draw(ggplot(share, aes(sites, r_squared)) + geom_line() + geom_point() + labs(x = "sites in the model", y = "R squared of age"), "share.svg")

# Are these the numbers of the course?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
