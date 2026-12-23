# The course's own code (inference/random_variables.Rmd), each figure saved, and the tables the other programs write.
library(dplyr); library(rafalib)
picture <- function(file, plot, w = 7, h = 5) { svg(file, w, h); force(plot); invisible(dev.off()) }
save <- function(t, file) write.csv(t, file, row.names = FALSE, quote = FALSE)

# Compare the two diets.
dat <- read.csv("data/femaleMiceWeights.csv")
control <- filter(dat, Diet == "chow") %>% select(Bodyweight) %>% unlist
treatment <- filter(dat, Diet == "hf") %>% select(Bodyweight) %>% unlist
obsdiff <- mean(treatment) - mean(control)
diets <- dat %>% group_by(diet = Diet) %>% summarise(mice = n(), mean = mean(Bodyweight), sd = sd(Bodyweight), lightest = min(Bodyweight), heaviest = max(Bodyweight))
with(diets, cat(sprintf("%s: %d mice, mean %.3f g, from %s to %s g\n", diet, mice, mean, lightest, heaviest), sep = ""))
cat(sprintf("difference: %.3f g, %.0f%%\n", obsdiff, 100 * obsdiff / mean(control)))

# Weigh other mice.
set.seed(1)
population <- unlist(read.csv("data/femaleControlsPopulation.csv"))
three <- c()
control <- sample(population, 12); three[1] <- mean(control)
control <- sample(population, 12); three[2] <- mean(control)
control <- sample(population, 12); three[3] <- mean(control)
cat(sprintf("%d control mice; the means of three samples of 12: %s g\n", length(population), paste(sprintf("%.2f", three), collapse = ", ")))

# Let chance make the differences.
control <- sample(population, 12)
treatment <- sample(population, 12)
cat(sprintf("one difference without a diet: %.3f g\n", mean(treatment) - mean(control)))
n <- 10000
null <- vector("numeric", n)
for (i in 1:n) {
  control <- sample(population, 12)
  treatment <- sample(population, 12)
  null[i] <- mean(treatment) - mean(control)
}
cat(sprintf("%d of 10000 differences are %.2f g or more: p-value %s\n", sum(null >= obsdiff), obsdiff, mean(null >= obsdiff)))

# Describe many numbers by their distribution.
load("data/father.son.rda")
x <- father.son$fheight
ten <- sample(x, 10)
cat(sprintf("ten of the %d fathers: %s inches\n", length(x), paste(sprintf("%.1f", ten), collapse = ", ")))
smallest <- floor(min(x))
largest <- ceiling(max(x))
values <- seq(smallest, largest, len = 300)
heightecdf <- ecdf(x)
picture("heights_ecdf.svg", plot(values, heightecdf(values), type = "l", xlab = "a (Height in inches)", ylab = "Pr(x <= a)"))
bins <- seq(smallest, largest)
picture("heights.svg", hist(x, breaks = bins, xlab = "Height (in inches)", main = "Adult men heights"))
cat(sprintf("taller than 72 inches: %d men\n", sum(x > 72)))

# Watch the null distribution grow.
n <- 100
hundred <- data.frame(number = 1:n, difference = NA, y = NA)
picture("null_grows.svg", {
  nullplot(-5, 5, 1, 30, xlab = "Observed differences (grams)", ylab = "Frequency")
  totals <- vector("numeric", 11)
  for (i in 1:n) {
    control <- sample(population, 12)
    treatment <- sample(population, 12)
    nulldiff <- mean(treatment) - mean(control)
    j <- pmax(pmin(round(nulldiff) + 6, 11), 1)
    totals[j] <- totals[j] + 1
    text(j - 6, totals[j], pch = 15, round(nulldiff, 1))
    hundred[i, 2:3] <- c(nulldiff, totals[j])
  }
})

# Mark the difference of the diets.
picture("null.svg", {
  hist(null, freq = TRUE)
  abline(v = obsdiff, col = "red", lwd = 2)
})

# Replace the simulation by a formula.
normal <- 1 - pnorm(obsdiff, mean(null), sd(null))
cat(sprintf("the differences have mean %.4f and SD %.3f; the normal curve gives a p-value of %.4f\n", mean(null), sd(null), normal))

# Save the results.
save(diets, "diets.csv")
save(data.frame(what = c(paste("mean of sample", 1:3), paste("height", 1:10)), value = c(three, ten)), "picked.csv")
save(data.frame(from = -7:6, count = sapply(-7:6, function(b) sum(null > b & null <= b + 1))), "null.csv")
save(data.frame(inches = bins, share = heightecdf(bins)), "heights.csv")
save(hundred, "hundred.csv")
write.csv(data.frame(what = c("observed difference", "p-value, by counting", "mean of the differences", "SD of the differences", "p-value, by the normal curve"),
                     value = c(obsdiff, mean(null >= obsdiff), mean(null), sd(null), normal)), "answers.csv", row.names = FALSE)
cat("saved diets.csv picked.csv null.csv heights.csv hundred.csv answers.csv\n")
