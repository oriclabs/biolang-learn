# The course's own code (inference/confidence_intervals.Rmd), each figure saved, and the tables the other programs write.
library(rafalib)
picture <- function(file, plot, w = 7, h = 8) { svg(file, w, h); force(plot); invisible(dev.off()) }
save <- function(t, file) write.csv(t, file, row.names = FALSE, quote = FALSE)

# Take a sample of 30 mice.
set.seed(1)
dat <- read.csv("data/mice_pheno.csv")
chowPopulation <- dat[dat$Sex == "F" & dat$Diet == "chow", 3]
mu_chow <- mean(chowPopulation)
N <- 30
chow <- sample(chowPopulation, N)
se <- sd(chow) / sqrt(N)
cat(sprintf("mean of all %d mice: %.3f g; of a sample of 30: %.3f g, standard error %.3f g\n", length(chowPopulation), mu_chow, mean(chow), se))

# Build the interval.
cat(sprintf("share of the normal curve within 2 SDs: %.4f\n", pnorm(2) - pnorm(-2)))
Q <- qnorm(1 - 0.05 / 2)
interval <- c(mean(chow) - Q * se, mean(chow) + Q * se)
cat(sprintf("95%% confidence interval: %.3f to %.3f g; the true mean is %s\n", interval[1], interval[2], if (interval[1] < mu_chow & interval[2] > mu_chow) "inside" else "outside"))
first <- interval

# Repeat it 250 times.
B <- 250
repeated <- function(N, Q, name) {
  rows <- data.frame(row = paste(name, 1:B), low = NA, high = NA, covered = NA)
  picture(paste0("intervals_", name, ".svg"), {
    mypar()
    plot(mean(chowPopulation) + c(-7, 7), c(1, 1), type = "n",
         xlab = "weight", ylab = "interval", ylim = c(1, B))
    abline(v = mean(chowPopulation))
    for (i in 1:B) {
      chow <- sample(chowPopulation, N)
      se <- sd(chow) / sqrt(N)
      interval <- c(mean(chow) - Q * se, mean(chow) + Q * se)
      covered <- mean(chowPopulation) <= interval[2] & mean(chowPopulation) >= interval[1]
      color <- ifelse(covered, 1, 2)
      lines(interval, c(i, i), col = color)
      rows[i, 2:4] <- c(interval, covered)
    }
  })
  cat(sprintf("%s: %d of 250 intervals hold the true mean\n", name, sum(rows$covered)))
  rows
}
large <- repeated(30, Q, "n30")

# Try it with 5 mice.
small <- repeated(5, Q, "n5")

# Use the t-distribution.
cat(sprintf("limits for 95%%: %.3f by the normal curve, %.3f by the t-distribution with 4 degrees of freedom\n", Q, qt(1 - 0.05 / 2, df = 4)))
small_t <- repeated(5, qt(1 - 0.05 / 2, df = 4), "n5_t")

# Count ten thousand intervals.
share <- function(N, Q, back) mean(replicate(10000, {
  chow <- sample(chowPopulation, N, replace = back)
  abs(mean(chow) - mu_chow) <= Q * sd(chow) / sqrt(N)
}))
kinds <- data.frame(what = c("30 mice, normal curve", "5 mice, normal curve", "5 mice, t-distribution", "30 mice put back, t-distribution"),
                    N = c(30, 5, 5, 30), limit = c(Q, Q, qt(0.975, 4), qt(0.975, 29)), back = c(FALSE, FALSE, FALSE, TRUE))
kinds$covered <- mapply(share, kinds$N, kinds$limit, kinds$back)
with(kinds, cat(sprintf("%s: %.1f%% of 10000 intervals hold the true mean\n", what, 100 * covered), sep = ""))

# Read a p-value from an interval.
dat <- read.csv("data/femaleMiceWeights.csv")
control <- dat[which(dat$Diet == "chow"), 2]
treatment <- dat[which(dat$Diet == "hf"), 2]
diets <- rbind(t.test(treatment, control)$conf.int, t.test(treatment, control, conf.level = 0.9)$conf.int)
diets <- data.frame(level = c("95%", "90%"), low = diets[, 1], high = diets[, 2])
with(diets, cat(sprintf("difference of the diets, %s interval: %.3f to %.3f g\n", level, low, high), sep = ""))
cat(sprintf("p-value: %.4f\n", t.test(treatment, control)$p.value))

# Save the results.
save(rbind(data.frame(row = "one sample", low = first[1], high = first[2], covered = 1), large, small, small_t), "intervals.csv")
write.csv(kinds[c("what", "limit", "covered")], "coverage.csv", row.names = FALSE)
save(diets, "diets.csv")
cat("saved intervals.csv coverage.csv diets.csv\n")
