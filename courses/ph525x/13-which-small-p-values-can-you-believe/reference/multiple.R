# The course's own code (advinference/multiple_testing.Rmd), each figure saved, and the tables the other programs write.
# The course repeats its two large simulations 1,000 times; here it is 200, which takes a fifth of the time.
suppressMessages({ library(genefilter); library(rafalib); library(qvalue) })
picture <- function(file, plot, w = 7, h = 5) { if (grepl("png$", file)) png(file, w * 100, h * 100, res = 100) else svg(file, w, h); force(plot); invisible(dev.off()) }
save <- function(t, file) write.csv(t, file, row.names = FALSE, quote = FALSE)

# Test 10,000 diets that do nothing.
population <- unlist(read.csv("data/femaleControlsPopulation.csv"))
alpha <- 0.05
N <- 12
m <- 10000
set.seed(1)
pvals <- replicate(m, {
  control <- sample(population, N)
  treatment <- sample(population, N)
  t.test(treatment, control)$p.value
})
none <- sum(pvals < 0.05)
cat(sprintf("no diet works: %d of %d tests are significant\n", none, m))

# Let one diet in ten work.
p0 <- 0.90
m0 <- m * p0
m1 <- m - m0
nullHypothesis <- c(rep(TRUE, m0), rep(FALSE, m1))
delta <- 3
one_by_one <- function(N) sapply(1:m, function(i) {
  control <- sample(population, N)
  treatment <- sample(population, N)
  if (!nullHypothesis[i]) treatment <- treatment + delta
  t.test(treatment, control)$p.value
})
count <- function(calls) c(V = sum(nullHypothesis & calls), S = sum(!nullHypothesis & calls))
set.seed(1)
pvals <- one_by_one(N)
first <- count(pvals < alpha)
cat(sprintf("false positives %d of %d, true positives %d of %d\n", first["V"], m0, first["S"], m1))
VandS <- replicate(10, count(one_by_one(N) < alpha))
runs <- data.frame(run = 1:10, false_positives = VandS["V", ], true_positives = VandS["S", ])
cat(sprintf("ten more runs: false positives %d to %d, true positives %d to %d\n", min(runs$false_positives), max(runs$false_positives), min(runs$true_positives), max(runs$true_positives)))

# Allow no mistake at all.
cat(sprintf("chance of a mistake in 10000 tests at 0.01: %.4f\n", 1 - 0.99^10000))
sidak <- 1 - (1 - alpha)^(1 / m)
cat(sprintf("limits: Sidak %.3g, Bonferroni %.3g\n", sidak, alpha / m))
bonferroni <- count(pvals < alpha / m)
cat(sprintf("Bonferroni: false positives %d, true positives %d\n", bonferroni["V"], bonferroni["S"]))
set.seed(1)
six <- count(one_by_one(6) < alpha / m)
cat(sprintf("Bonferroni with 6 mice: false positives %d, true positives %d\n", six["V"], six["S"]))

# Accept a share of mistakes.
g <- factor(c(rep(0, N), rep(1, N)))
experiment <- function() {
  controls <- matrix(sample(population, N * m, replace = TRUE), nrow = m)
  treatments <- matrix(sample(population, N * m, replace = TRUE), nrow = m)
  treatments[which(!nullHypothesis), ] <- treatments[which(!nullHypothesis), ] + delta
  rowttests(cbind(controls, treatments), g)$p.value
}
B <- 200
share <- function(calls) { R <- sum(calls); c(R, ifelse(R > 0, sum(nullHypothesis & calls) / R, 0)) }
set.seed(1)
Qs <- replicate(B, share(experiment() < alpha))[2, ]
picture("shares.svg", { mypar(1, 1); hist(Qs) }, 5.25, 5.25)
cat(sprintf("p-value below 0.05: FDR %.3f\n", mean(Qs)))
set.seed(1)
pvals <- experiment()
picture("pvalues.svg", {
  h <- hist(pvals, breaks = seq(0, 1, 0.05))
  polygon(c(0, 0.05, 0.05, 0), c(0, 0, h$counts[1], h$counts[1]), col = "grey")
  abline(h = m0 / 20)
})
bars <- data.frame(bar = sprintf("%.2f", h$breaks[-21]), tests = h$counts)
picture("pvalues_fine.svg", {
  h <- hist(pvals, breaks = seq(0, 1, 0.01))
  polygon(c(0, 0.01, 0.01, 0), c(0, 0, h$counts[1], h$counts[1]), col = "grey")
  abline(h = m0 / 100)
})
cat(sprintf("p-values below 0.05: %d, below 0.01: %d\n", bars$tests[1], h$counts[1]))

# Choose the limit from the p-values.
i <- seq(along = pvals)
picture("ranks.png", {
  mypar(1, 2)
  plot(i, sort(pvals))
  abline(0, 1 / m * alpha)
  plot(i[1:15], sort(pvals)[1:15], main = "Close-up")
  abline(0, 1 / m * alpha)
}, 10.5, 5.25)
k <- max(which(sort(pvals) < i / m * alpha))
cutoff <- sort(pvals)[k]
cat(sprintf("Benjamini-Hochberg: %d tests, p-values up to %.2g\n", k, cutoff))
fdr <- p.adjust(pvals, method = "fdr")
bonf <- count(pvals < alpha / m)
cat(sprintf("FDR below 5%%: %d tests, below 50%%: %d; Bonferroni: %d\n", sum(fdr < 0.05), sum(fdr < 0.5), sum(bonf)))
picture("fdr.png", {
  mypar(1, 1)
  plot(pvals, fdr, log = "xy")
  abline(h = alpha, v = cutoff)
}, 5.25, 5.25)

# Check that it keeps its promise.
res <- replicate(B, share(p.adjust(experiment(), method = "fdr") < alpha))
Qs2 <- res[2, ]
picture("shares_bh.svg", { mypar(1, 1); hist(Qs2, main = "Histogram of Qs", xlab = "Qs") }, 5.25, 5.25)
cat(sprintf("Benjamini-Hochberg at 5%%: FDR %.3f, no test called in %.1f%% of the runs\n", mean(Qs2), mean(res[1, ] == 0) * 100))

# Estimate how many tests are null.
lambda <- 0.1
pi0 <- sum(pvals > lambda) / ((1 - lambda) * m)
picture("pi0.svg", {
  hist(pvals, breaks = seq(0, 1, 0.05), freq = FALSE)
  abline(h = pi0)
})
found <- qvalue(pvals)
qvals <- found$qvalues
picture("qvalues.png", { mypar(1, 1); plot(pvals, qvals) }, 5.25, 5.25)
cat(sprintf("share of nulls: %.3f with lambda 0.1, %.3f from the spline\n", pi0, found$pi0))
cat(sprintf("q-value below 5%%: %d tests, below 50%%: %d\n", sum(qvals < 0.05), sum(qvals < 0.5)))

# Save the results.
save(runs, "runs.csv")
save(bars, "bars.csv")
best <- order(pvals)[1:15]
save(data.frame(rank = 1:15, test = best, p = pvals[best], fdr = fdr[best], q = qvals[best]), "best.csv")
write.csv(data.frame(what = c("significant when no diet works", "false positives", "true positives", "Bonferroni", "Bonferroni with 6 mice", "FDR of p below 0.05", "FDR of Benjamini-Hochberg", "tests of Benjamini-Hochberg", "tests at an FDR of 50%", "share of nulls", "share of nulls from the spline", "tests with a q-value below 50%"),
                     value = c(none, first, sum(bonferroni), sum(six), mean(Qs), mean(Qs2), k, sum(fdr < 0.5), pi0, found$pi0, sum(qvals < 0.5))), "answers.csv", row.names = FALSE)
cat("saved runs.csv bars.csv best.csv answers.csv\n")
