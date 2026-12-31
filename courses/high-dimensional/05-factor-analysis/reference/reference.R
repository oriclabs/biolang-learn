# The lesson in R, written by us: R's factanal, as in the course, and plots of ggplot2.
# Run from the lesson's folder, with data/ beside it.
suppressPackageStartupMessages(library(ggplot2))

draw <- function(plot, file, width = 4.8, height = 3.4) {
  svg(file, width = width, height = height)
  print(plot)
  invisible(dev.off())
}

# Is one hidden factor enough?
patients <- readRDS("data/prostate.rds")[c("lcavol", "lweight", "lbph", "lcp", "lpsa")]
one <- factanal(patients, 1)
print(one)

# Are two enough?
# A finer end of the search and of the rotation than factanal's own, so that the last digits are settled.
two <- factanal(patients, 2, rotation = "none", control = list(opt = list(factr = 10, pgtol = 1e-12)))
two$loadings[] <- varimax(two$loadings, eps = 1e-15)$loadings
print(two)
loadings <- data.frame(variable = names(patients), factor1 = two$loadings[, 1], factor2 = two$loadings[, 2], communality = 1 - two$uniquenesses, uniqueness = two$uniquenesses)
loadings[2:3] <- sweep(loadings[2:3], 2, sign(colSums(loadings[2:3])), "*")
write.csv(loadings, "loadings.csv", row.names = FALSE)
tests <- data.frame(factors = 1:2, chi2 = c(one$STATISTIC, two$STATISTIC), df = c(one$dof, two$dof), p = c(one$PVAL, two$PVAL), cumulative = c(sum(one$loadings^2), sum(two$loadings^2)) / 5)
print(tests)
write.csv(tests, "tests.csv", row.names = FALSE)
print(try(factanal(patients, 3), silent = TRUE))

# What do the factors stand for?
draw(ggplot(loadings, aes(factor1, factor2)) + geom_hline(yintercept = 0, colour = "#999999") + geom_vline(xintercept = 0, colour = "#999999") + geom_point() +
  geom_text(aes(label = variable), nudge_y = 0.06, colour = "#2a78d6") + labs(x = "Factor 1", y = "Factor 2"), "loadings.svg", 4.8, 4)

# How well do two factors explain the correlations?
m <- as.matrix(loadings[2:3])
at <- which(lower.tri(diag(5)), arr.ind = TRUE)
pairs <- data.frame(pair = paste(names(patients)[at[, 2]], "and", names(patients)[at[, 1]]), observed = cor(patients)[at], explained = tcrossprod(m)[at])
print(pairs)
write.csv(pairs, "pairs.csv", row.names = FALSE)

# Are these the numbers of the course?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
