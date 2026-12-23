# The course's own code (inference/clt_in_practice.Rmd), each figure saved, and the tables the other programs write.
library(dplyr); library(rafalib)
# 40,000 points make a large SVG, so these figures are PNG.
picture <- function(file, plot, w = 7.5, h = 7.5) { png(file, w, h, units = "in", res = 100, type = "cairo"); force(plot); invisible(dev.off()) }
save <- function(t, file) write.csv(t, file, row.names = FALSE, quote = FALSE)

# Take all mice as the population.
dat <- read.csv("data/mice_pheno.csv")
controlPopulation <- filter(dat, Sex == "F" & Diet == "chow") %>% select(Bodyweight) %>% unlist
hfPopulation <- filter(dat, Sex == "F" & Diet == "hf") %>% select(Bodyweight) %>% unlist
mu_hf <- mean(hfPopulation)
mu_control <- mean(controlPopulation)
sd_hf <- popsd(hfPopulation)
sd_control <- popsd(controlPopulation)
populations <- data.frame(diet = c("chow", "hf"), mice = c(length(controlPopulation), length(hfPopulation)), mean = c(mu_control, mu_hf),
                          sd = c(sd_control, sd_hf), sample_sd = c(sd(controlPopulation), sd(hfPopulation)))
with(populations, cat(sprintf("%s: %d female mice, mean %.3f g, SD %.4f, with n - 1 %.4f\n", diet, mice, mean, sd, sample_sd), sep = ""))
cat(sprintf("difference: %.3f g\n", mu_hf - mu_control))

# Repeat an experiment ten thousand times.
set.seed(1)
N <- 12
hf <- sample(hfPopulation, 12)
control <- sample(controlPopulation, 12)
cat(sprintf("one experiment with 12 mice each: a difference of %.2f g\n", mean(hf) - mean(control)))
Ns <- c(3, 12, 25, 50)
B <- 10000
res <- sapply(Ns, function(n) {
  replicate(B, mean(sample(hfPopulation, n)) - mean(sample(controlPopulation, n)))
})
picture("differences.png", {
  mypar(2, 2)
  for (i in seq(along = Ns)) {
    titleavg <- signif(mean(res[, i]), 3)
    titlesd <- signif(popsd(res[, i]), 3)
    title <- paste0("N=", Ns[i], " Avg=", titleavg, " SD=", titlesd)
    qqnorm(res[, i], main = title)
    qqline(res[, i], col = 2)
  }
})

# Compare the spread with what theory says.
line <- function(x) { q <- quantile(x, c(0.25, 0.75)); unname(diff(q) / diff(qnorm(c(0.25, 0.75)))) }
beyond <- function(x) mean(abs(x) > 1.96)
spread <- data.frame(n = Ns, mean = colMeans(res), sd = apply(res, 2, popsd), theory = sqrt(sd_hf^2 / Ns + sd_control^2 / Ns), slope = apply(res, 2, line))
spread$exact <- sqrt(sd_hf^2 / Ns * (1 - (Ns - 1) / (length(hfPopulation) - 1)) + sd_control^2 / Ns * (1 - (Ns - 1) / (length(controlPopulation) - 1)))
with(spread, cat(sprintf("n = %d: mean %.3f, SD %.4f; theory %.4f, for mice that are not put back %.4f\n", n, mean, sd, theory, exact), sep = ""))

# Divide by the estimated standard error.
computetstat <- function(n) {
  y <- sample(hfPopulation, n)
  x <- sample(controlPopulation, n)
  (mean(y) - mean(x)) / sqrt(var(y) / n + var(x) / n)
}
res <- sapply(Ns, function(n) {
  replicate(B, computetstat(n))
})
picture("ratios.png", {
  mypar(2, 2)
  for (i in seq(along = Ns)) {
    qqnorm(res[, i], main = Ns[i])
    qqline(res[, i], col = 2)
  }
})

# Count how often the normal curve would be wrong.
# The same without a difference: both groups from the chow mice.
nodiet <- function(n) {
  y <- sample(controlPopulation, n)
  x <- sample(controlPopulation, n)
  (mean(y) - mean(x)) / sqrt(var(y) / n + var(x) / n)
}
null <- sapply(Ns, function(n) replicate(B, nodiet(n)))
tails <- data.frame(n = Ns, mean = colMeans(res), sd = apply(res, 2, sd), slope = apply(res, 2, line), smallest = apply(res, 2, min), largest = apply(res, 2, max), false_alarms = apply(null, 2, beyond))
with(tails, cat(sprintf("n = %d: ratios from %.1f to %.1f; without a diet %.1f%% are beyond 1.96\n", n, smallest, largest, 100 * false_alarms), sep = ""))

# Save the results.
save(populations, "populations.csv")
save(spread, "spread.csv")
save(tails, "tails.csv")
cat("saved populations.csv spread.csv tails.csv\n")
