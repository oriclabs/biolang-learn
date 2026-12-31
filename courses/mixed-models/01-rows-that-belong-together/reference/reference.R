# The lesson in R, written by us: the lme4 package, as in the course, and plots of ggplot2.
# Run from the lesson's folder, with data/ beside it.
library(lme4)
library(ggplot2)

draw <- function(plot, file, width = 4.8, height = 3.4) {
  svg(file, width = width, height = height)
  print(plot)
  invisible(dev.off())
}

# What was measured, and on what?
fields <- read.csv("data/irrigation.csv")
levels <- data.frame(what = c("field", "irrigation", "variety"), count = sapply(fields[1:3], function(v) length(unique(v))))
print(levels)
draw(ggplot(fields, aes(field, yield, colour = variety)) + geom_point(size = 2.5), "fields.svg")

# What happens when every row counts?
rows_count <- anova(lm(yield ~ irrigation, fields))
print(rows_count)

# What happens when every field counts once?
means <- aggregate(yield ~ field + irrigation, fields, mean)
fields_count <- anova(lm(yield ~ irrigation, means))
print(fields_count)

# How alike are the rows of one field?
model <- lmer(yield ~ irrigation * variety + (1 | field), fields)
print(summary(model), correlation = FALSE)
v <- as.data.frame(VarCorr(model))$vcov
alike <- v[1] / sum(v)
effective <- nrow(fields) / (1 + alike)

# What does a mixed model do with all rows?
s <- coef(summary(model))
both <- data.frame(term = rownames(s), estimate = s[, 1], error_rows = coef(summary(lm(yield ~ irrigation * variety, fields)))[, 2], error = s[, 2], t = s[, 3])
print(both)

# How often would the wrong count mislead us?
set.seed(1)
chance <- function(d) anova(lm(yield ~ irrigation, d))[1, "Pr(>F)"] < 0.05
trials <- replicate(1000, {
  d <- data.frame(field = rep(1:8, each = 2), irrigation = rep(paste0("i", 1:4), each = 4))
  d$yield <- rep(rnorm(8, 0, sqrt(v[1])), each = 2) + rnorm(16, 0, sqrt(v[2]))
  c(chance(d), chance(aggregate(yield ~ field + irrigation, d, mean)))
})
print(rowMeans(trials))
row <- function(test, a) data.frame(test = test, F = a[1, "F value"], df = a[2, "Df"], p = a[1, "Pr(>F)"])
write.csv(levels, "levels.csv", row.names = FALSE)
write.csv(rbind(row("every row", rows_count), row("every field once", fields_count)), "tests.csv", row.names = FALSE)
write.csv(both, "fixed.csv", row.names = FALSE)
write.csv(data.frame(what = c("variance between fields", "variance within fields", "share between fields", "worth in independent rows"), value = c(v, alike, effective)), "summary.csv", row.names = FALSE)

# Are these the numbers of the course?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
