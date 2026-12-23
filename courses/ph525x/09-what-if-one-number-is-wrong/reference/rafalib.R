# The course's own code (robust/robust_summaries.Rmd and robust/ranktest.Rmd), each figure saved, and the tables the other programs write.
library(rafalib)
picture <- function(file, plot, w = 7, h = 7) { svg(file, w, h); force(plot); invisible(dev.off()) }
save <- function(t, file) write.csv(t, file, row.names = FALSE)

# Make one mistake in a hundred.
set.seed(1)
x <- c(rnorm(100, 0, 1)) ## real distribution
clean <- x
x[23] <- 100 ## mistake made in 23th measurement
picture("outlier_box.svg", boxplot(x))
cat("The average is", format(mean(x), digits = 4), "and the SD is", format(sd(x), digits = 4), "\n")

# Use the median and the MAD.
summaries <- data.frame(what = c("mean", "median", "SD", "MAD"), before = c(mean(clean), median(clean), sd(clean), mad(clean)), after = c(mean(x), median(x), sd(x), mad(x)))
with(summaries, cat(sprintf("%s: %.3f before the mistake, %.3f after it\n", what, before, after), sep = ""))

# Make two mistakes in one row.
set.seed(1)
x <- rnorm(100, 0, 1) ## real distribution
x[23] <- 100 ## mistake made in 23th measurement
y <- rnorm(100, 0, 1) ## real distribution
without <- cor(x[-23], y[-23])
y[23] <- 84 ## similar mistake made in 23th measurement
picture("outlier_scatter.svg", {
  mypar()
  plot(x, y, main = paste0("correlation=", round(cor(x, y), 3)),
       pch = 21, bg = 1, xlim = c(-3, 100), ylim = c(-3, 100))
  abline(0, 1)
})
cat(sprintf("correlation of 100 pairs with one mistake: %.3f; without that pair %.3f\n", cor(x, y), without))

# Replace values by ranks.
picture("ranks.svg", {
  mypar(1, 2)
  plot(x, y, main = paste0("correlation=", round(cor(x, y), 3)), pch = 21, bg = 1, xlim = c(-3, 100), ylim = c(-3, 100))
  plot(rank(x), rank(y), main = paste0("correlation=", round(cor(x, y, method = "spearman"), 3)),
       pch = 21, bg = 1, xlim = c(-3, 100), ylim = c(-3, 100))
  abline(0, 1)
}, 10.5, 5.25)
cat(sprintf("Spearman's correlation: %.3f\n", cor(x, y, method = "spearman")))
correlations <- data.frame(what = c("Pearson", "Spearman"), with_mistake = c(cor(x, y), cor(x, y, method = "spearman")), without = c(without, cor(x[-23], y[-23], method = "spearman")))

# Take the log of ratios.
x <- 2^(rnorm(100))
y <- 2^(rnorm(100))
ratios <- x / y
logratios <- log2(ratios)
picture("log_ratios.svg", {
  mypar(1, 2)
  hist(ratios)
  hist(logratios)
}, 10.5, 5.25)
cat(sprintf("100 ratios without any effect: mean %.2f, from %.3f to %.1f; %d are above 1\n", mean(ratios), min(ratios), max(ratios), sum(ratios > 1)))
cat(sprintf("their logs: mean %.2f, from %.2f to %.2f\n", mean(logratios), min(logratios), max(logratios)))
x <- 2^seq(1, 5)
y <- c(rev(1 / x), 1, x)
Names <- c(paste0("1/", rev(x)), 1, x)
picture("log_symmetry.svg", {
  mypar(1, 2)
  plot(seq(along = y), y, xlab = "", ylab = "", type = "n", xaxt = "n")
  text(seq(along = y), y, Names, cex = 1.2)
  abline(h = 1)
  plot(seq(along = y), y, xlab = "", ylab = "", type = "n", log = "y", xaxt = "n")
  text(seq(along = y), y, Names, cex = 1.2)
  abline(h = 1)
}, 10.5, 5.25)

# Test with ranks.
set.seed(779) ## 779 picked for illustration purposes
N <- 25
x <- rnorm(N, 0, 1)
y <- rnorm(N, 0, 1)
before <- c(t.test(x, y)$p.value, wilcox.test(x, y)$p.value)
x[1] <- 5
x[2] <- 7
after <- c(t.test(x, y)$p.value, wilcox.test(x, y)$p.value)
tests <- data.frame(what = c("t-test", "Wilcoxon"), before, after)
with(tests, cat(sprintf("%s: p-value %.4f before the mistakes, %.4f after them\n", what, before, after), sep = ""))

# See what the ranks do.
xrank <- rank(c(x, y))[seq(along = x)]
yrank <- rank(c(x, y))[-seq(along = x)]
ws <- sapply(x, function(z) rank(c(z, y))[1] - 1)
picture("rank_test.svg", {
  mypar(1, 2)
  stripchart(list(x, y), vertical = TRUE, ylim = c(-7, 7), ylab = "Observations", pch = 21, bg = 1)
  abline(h = 0)
  stripchart(list(xrank, yrank), vertical = TRUE, ylab = "Ranks", pch = 21, bg = 1, cex = 1.25)
  text(rep(1.05, length(ws)), xrank, ws, cex = 0.8)
}, 10.5, 5.25)
W <- sum(ws)
n1 <- length(x)
n2 <- length(y)
Z <- (mean(ws) - n2 / 2) / sqrt(n2 * (n1 + n2 + 1) / 12 / n1)
cat(sprintf("W = %.0f of %d pairs; Z = %.3f, p-value %.4f by the normal curve\n", W, n1 * n2, Z, 2 * pnorm(-abs(Z))))

# Save the results.
save(summaries, "summaries.csv")
save(correlations, "correlations.csv")
save(data.frame(what = c("ratios", "logs"), mean = c(mean(ratios), mean(logratios)), median = c(median(ratios), median(logratios)), smallest = c(min(ratios), min(logratios)), largest = c(max(ratios), max(logratios))), "ratios.csv")
save(tests, "tests.csv")
save(data.frame(number = seq_along(x), value = x, rank = xrank, below = unname(ws)), "ranks.csv")
save(data.frame(what = c("W", "Z", "p-value by the normal curve"), value = c(W, Z, 2 * pnorm(-abs(Z)))), "rank_test.csv")
cat("saved summaries.csv correlations.csv ratios.csv tests.csv ranks.csv rank_test.csv\n")
