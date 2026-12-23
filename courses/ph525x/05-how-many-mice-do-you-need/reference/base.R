# The course's own code (inference/power_calculations.Rmd), each figure saved, and the tables the other programs write.
library(dplyr)
picture <- function(file, plot, w = 7, h = 5) { svg(file, w, h); force(plot); invisible(dev.off()) }
save <- function(t, file) write.csv(t, file, row.names = FALSE, quote = FALSE)

# Miss a real difference.
dat <- read.csv("data/mice_pheno.csv")
controlPopulation <- filter(dat, Sex == "F" & Diet == "chow") %>% select(Bodyweight) %>% unlist
hfPopulation <- filter(dat, Sex == "F" & Diet == "hf") %>% select(Bodyweight) %>% unlist
mu_hf <- mean(hfPopulation)
mu_control <- mean(controlPopulation)
cat(sprintf("true difference: %.3f g, %.1f%%\n", mu_hf - mu_control, (mu_hf - mu_control) / mu_control * 100))
set.seed(1)
N <- 5
hf <- sample(hfPopulation, N)
control <- sample(controlPopulation, N)
missed <- t.test(hf, control)$p.value
cat(sprintf("5 mice of each diet: p-value %.4f\n", missed))

# Measure the power of 12 mice.
reject <- function(N, alpha = 0.05) {
  hf <- sample(hfPopulation, N)
  control <- sample(controlPopulation, N)
  pval <- t.test(hf, control)$p.value
  pval < alpha
}
cat(sprintf("one experiment with 12 mice: %s\n", if (reject(12)) "significant" else "not significant"))
B <- 2000
N <- 12
twelve <- mean(replicate(B, reject(N)))
cat(sprintf("12 mice of each diet: %.1f%% of 2000 experiments are significant\n", 100 * twelve))

# Add more mice.
Ns <- seq(5, 50, 5)
power <- sapply(Ns, function(N) {
  rejections <- replicate(B, reject(N))
  mean(rejections)
})
picture("power_by_size.svg", plot(Ns, power, type = "b"))
by_size <- data.frame(mice = Ns, power = power)
cat(sprintf("%d mice: power %.3f\n", Ns, power), sep = "")

# Be stricter.
N <- 30
alphas <- c(0.1, 0.05, 0.01, 0.001, 0.0001)
power <- sapply(alphas, function(alpha) {
  rejections <- replicate(B, reject(N, alpha = alpha))
  mean(rejections)
})
picture("power_by_alpha.svg", plot(alphas, power, xlab = "alpha", type = "b", log = "x"))
by_alpha <- data.frame(alpha = alphas, power = power)
with(by_alpha, cat(sprintf("alpha %s: power %.3f\n", format(alpha, scientific = FALSE, drop0trailing = TRUE, trim = TRUE), power), sep = ""))

# Watch p-values shrink.
calculatePvalue <- function(N) {
  hf <- sample(hfPopulation, N)
  control <- sample(controlPopulation, N)
  t.test(hf, control)$p.value
}
Ns <- seq(10, 200, by = 10)
Ns_rep <- rep(Ns, each = 10)
pvalues <- sapply(Ns_rep, calculatePvalue)
picture("pvalues.svg", {
  plot(Ns_rep, pvalues, log = "y", xlab = "sample size",
       ylab = "p-values")
  abline(h = c(.01, .05), col = "red", lwd = 2)
})
shrinking <- data.frame(mice = Ns, median = as.vector(tapply(pvalues, Ns_rep, median)), largest = as.vector(tapply(pvalues, Ns_rep, max)))
with(shrinking[c(1, 5, 10, 20), ], cat(sprintf("%d mice: median p-value %.1e, largest %.1e\n", mice, median, largest), sep = ""))

# Report the size of the effect.
N <- 12
hf <- sample(hfPopulation, N)
control <- sample(controlPopulation, N)
diff <- mean(hf) - mean(control)
interval <- t.test(hf, control)$conf.int / mean(control) * 100
sd_pool <- sqrt(((N - 1) * var(hf) + (N - 1) * var(control)) / (2 * N - 2))
cat(sprintf("12 mice: %.1f%% heavier, 95%% interval %.1f%% to %.1f%%; Cohen's d %.2f\n", diff / mean(control) * 100, interval[1], interval[2], diff / sd_pool))
population_d <- (mu_hf - mu_control) / sqrt((var(hfPopulation) + var(controlPopulation)) / 2)
cat(sprintf("all mice: Cohen's d %.2f\n", population_d))

# Compare with the formula.
formula <- sapply(by_size$mice, function(n) power.t.test(n = n, delta = population_d)$power)
by_size$formula <- formula
needed <- power.t.test(delta = population_d, power = 0.8)$n
cat(sprintf("formula: power %.3f with 12 mice, %.3f with 50; for a power of 80%% %.1f mice of each diet\n", power.t.test(n = 12, delta = population_d)$power, formula[10], needed))

# Save the results.
save(by_size, "power_by_size.csv")
save(transform(by_alpha, alpha = format(alpha, scientific = FALSE, drop0trailing = TRUE, trim = TRUE)), "power_by_alpha.csv")
save(shrinking, "pvalues.csv")
write.csv(data.frame(what = c("p-value with 5 mice", "power with 12 mice", "effect in percent", "lower end", "upper end", "Cohen's d of 12 mice", "Cohen's d of all mice", "mice for a power of 80%"),
                     value = c(missed, twelve, diff / mean(control) * 100, interval, diff / sd_pool, population_d, needed)), "answers.csv", row.names = FALSE)
cat("saved power_by_size.csv power_by_alpha.csv pvalues.csv answers.csv\n")
