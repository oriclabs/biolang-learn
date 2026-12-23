# The course's own code (linear/linear_models_in_practice.Rmd), each figure saved, and the tables the other programs write.
library(RColorBrewer)
picture <- function(file, plot, w = 7, h = 7) { svg(file, w, h); force(plot); invisible(dev.off()) }
save <- function(t, file) write.csv(t, file, row.names = FALSE)

# Look at the two diets.
set.seed(1) #same jitter in stripchart
dat <- read.csv("data/femaleMiceWeights.csv", stringsAsFactors = TRUE)
picture("diets.svg", stripchart(dat$Bodyweight ~ dat$Diet, vertical = TRUE, method = "jitter", main = "Bodyweight over Diet"))
s <- split(dat$Bodyweight, dat$Diet)
cat(sprintf("%s: %d mice, mean %.2f g\n", names(s), sapply(s, length), sapply(s, mean)), sep = "")

# Turn the diet into numbers.
X <- model.matrix(~ Diet, data = dat)
cat("columns of the design matrix:", colnames(X), "\n")
cat("first mouse:", X[1, ], "| last mouse:", X[nrow(X), ], "\n")

# Solve for the coefficients.
Y <- dat$Bodyweight
beta <- solve(t(X) %*% X) %*% t(X) %*% Y
cat(sprintf("by matrices: %.4f and %.4f\n", beta[1], beta[2]))
cat(sprintf("by the means: %.4f and %.4f\n", mean(s[["chow"]]), mean(s[["hf"]]) - mean(s[["chow"]])))

# Let lm do the work.
fit <- lm(Bodyweight ~ Diet, data = dat)
coefs <- coef(fit)
rows <- summary(fit)$coefficients
cat(sprintf("%s: %.4f, standard error %.4f, t %.3f, p-value %.2g\n", rownames(rows), rows[, 1], rows[, 2], rows[, 3], rows[, 4]), sep = "")
cat(sprintf("the diet explains %.1f%% of the variance\n", 100 * summary(fit)$r.squared))

# See the coefficients as arrows.
picture("arrows.svg", {
  stripchart(dat$Bodyweight ~ dat$Diet, vertical = TRUE, method = "jitter", main = "Bodyweight over Diet", ylim = c(0, 40), xlim = c(0, 3))
  a <- -0.25
  lgth <- .1
  cols <- brewer.pal(3, "Dark2")
  abline(h = 0)
  arrows(1 + a, 0, 1 + a, coefs[1], lwd = 3, col = cols[1], length = lgth)
  abline(h = coefs[1], col = cols[1])
  arrows(2 + a, coefs[1], 2 + a, coefs[1] + coefs[2], lwd = 3, col = cols[2], length = lgth)
  abline(h = coefs[1] + coefs[2], col = cols[2])
  legend("right", names(coefs), fill = cols, cex = .75, bg = "white")
})

# Compare with the t-test.
ttest <- t.test(s[["hf"]], s[["chow"]], var.equal = TRUE)
welch <- t.test(s[["hf"]], s[["chow"]])
cat(sprintf("t of the model %.6f, t of the t-test %.6f\n", rows[2, 3], ttest$statistic))
cat(sprintf("with equal variances: p-value %.4f; Welch's test: p-value %.4f\n", ttest$p.value, welch$p.value))

# Save the results.
save(data.frame(term = rownames(rows), estimate = rows[, 1], std_error = rows[, 2], t = rows[, 3], p = rows[, 4]), "coefficients.csv")
save(data.frame(mouse = seq_len(nrow(X)), intercept = X[, 1], diethf = X[, 2], weight = Y, fitted = fitted(fit), residual = resid(fit)), "design.csv")
save(data.frame(test = c("linear model", "t-test with equal variances", "Welch's t-test"), t = c(rows[2, 3], ttest$statistic, welch$statistic), df = c(fit$df.residual, ttest$parameter, welch$parameter), p = c(rows[2, 4], ttest$p.value, welch$p.value)), "tests.csv")
cat("saved coefficients.csv design.csv tests.csv\n")
