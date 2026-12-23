# The course's own code (inference/permutation_tests.Rmd), each figure saved, and the tables the other programs write.
library(dplyr)
picture <- function(file, plot, w = 7, h = 5) { svg(file, w, h); force(plot); invisible(dev.off()) }
save <- function(t, file) write.csv(t, file, row.names = FALSE, quote = FALSE)

# Read the weights.
set.seed(1)
dat <- read.csv("data/femaleMiceWeights.csv")
control <- filter(dat, Diet == "chow") %>% select(Bodyweight) %>% unlist
treatment <- filter(dat, Diet == "hf") %>% select(Bodyweight) %>% unlist
obsdiff <- mean(treatment) - mean(control)
cat(sprintf("12 mice of each diet: a difference of %.3f g\n", obsdiff))

# Shuffle the diets.
N <- 12
avgdiff <- replicate(1000, {
  all <- sample(c(control, treatment))
  newcontrols <- all[1:N]
  newtreatments <- all[(N + 1):(2 * N)]
  return(mean(newtreatments) - mean(newcontrols))
})
picture("shuffled_12.svg", {
  hist(avgdiff)
  abline(v = obsdiff, col = "red", lwd = 2)
})

# Count the larger differences.
large <- sum(abs(avgdiff) > abs(obsdiff))
p12 <- (large + 1) / (length(avgdiff) + 1)
cat(sprintf("%d of 1000 shuffled differences are larger: p-value %.4f; the t-test gives %.4f\n", large, p12, t.test(treatment, control)$p.value))
twelve <- c(obsdiff, large, p12, t.test(treatment, control)$p.value)
bins <- function(v) sapply(-7:6, function(b) sum(v > b & v <= b + 1))
counts <- data.frame(from = -7:6, twelve = bins(avgdiff))

# Do it with 5 mice.
N <- 5
control <- sample(control, N)
treatment <- sample(treatment, N)
obsdiff <- mean(treatment) - mean(control)
avgdiff <- replicate(1000, {
  all <- sample(c(control, treatment))
  newcontrols <- all[1:N]
  newtreatments <- all[(N + 1):(2 * N)]
  return(mean(newtreatments) - mean(newcontrols))
})
picture("shuffled_5.svg", {
  hist(avgdiff)
  abline(v = obsdiff, col = "red", lwd = 2)
})
large <- sum(abs(avgdiff) > abs(obsdiff))
p5 <- (large + 1) / (length(avgdiff) + 1)
cat(sprintf("5 mice of each diet: a difference of %.3f g; %d shuffled differences are larger: p-value %.4f; the t-test gives %.4f\n", obsdiff, large, p5, t.test(treatment, control)$p.value))
five <- c(obsdiff, large, p5, t.test(treatment, control)$p.value)
counts$five <- bins(avgdiff)

# Try every split.
all <- c(control, treatment)
splits <- combn(10, 5, function(i) mean(all[-i]) - mean(all[i]))
as_large <- sum(abs(splits) >= abs(obsdiff) - 1e-9)
cat(sprintf("%d ways to split 10 mice in two groups; %d give a difference at least as large: exact p-value %.4f\n", length(splits), as_large, as_large / length(splits)))
sizes <- 2:6
smallest <- data.frame(mice = sizes, splits = choose(2 * sizes, sizes), smallest = 2 / choose(2 * sizes, sizes))
with(smallest, cat(sprintf("%d mice of each: %d splits, smallest possible p-value %.4f\n", mice, splits, smallest), sep = ""))

# Save the results.
write.csv(data.frame(what = c("difference", "larger when shuffled", "p-value by shuffling", "p-value of the t-test"), twelve, five), "tests.csv", row.names = FALSE)
save(counts, "shuffled.csv")
save(smallest, "smallest.csv")
cat("saved tests.csv shuffled.csv smallest.csv\n")
