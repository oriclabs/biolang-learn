# The lesson in R, written by us: the tests of base R and the plots of ggplot2, as in the course.
# Run from the lesson's folder, with data/ beside it.
library(ggplot2)

draw <- function(plot, file, width = 4.8, height = 3.4) {
  svg(file, width = width, height = height)
  print(plot)
  invisible(dev.off())
}
boxes <- function(rows, x, y, file) draw(ggplot(rows, aes(.data[[x]], .data[[y]])) + geom_boxplot() + labs(x = x, y = y), file)
# The power of t-tests is in base R; the search goes on until 10 digits hold.
t_power <- function(...) power.t.test(..., strict = TRUE, tol = 1e-12)
# The course takes the package pwr for a linear model. This is the same formula, by the noncentral F distribution.
f2_needs <- function(u, f2, alpha, power) uniroot(function(v) pf(qf(alpha, u, v, lower.tail = FALSE), u, v, f2 * (u + v + 1), lower.tail = FALSE) - power, c(2, 1e6), tol = 1e-9)$root
plans <- NULL
plan <- function(what, effect, alpha, power, needed) plans <<- rbind(plans, data.frame(plan = what, effect = effect, alpha = alpha, power = power, needed = needed, rounded = ceiling(needed)))

# How many people for a medium effect?
plan("two groups, d = 0.5", 0.5, 0.05, 0.8, t_power(delta = 0.5, power = 0.8)$n)

# Which effect can 30 people in each group show?
plan("two groups of 30, smallest effect", t_power(n = 30, power = 0.8)$delta, 0.05, 0.8, 30)

# How does power grow?
curves <- expand.grid(n = seq(5, 100, 5), effect = c(0.2, 0.5, 0.8))
curves$power <- mapply(function(n, d) power.t.test(n = n, delta = d, strict = TRUE)$power, curves$n, curves$effect)
draw(ggplot(curves, aes(n, power, colour = factor(effect))) + geom_line() + geom_point() + geom_hline(yintercept = 0.8, colour = "grey50") +
  scale_colour_manual(values = c("#1B9E77", "#D95F02", "#7570B3")) + labs(x = "people in each group", colour = "effect"), "curves.svg")

# How many fish would have been enough?
fish <- read.csv("data/CS1-twosample.csv")
boxes(fish, "river", "length", "fish_box.svg")
print(t.test(length ~ river, data = fish, var.equal = TRUE))
plan("fish of two rivers, d = 0.94", 0.94, 0.05, 0.8, t_power(delta = 0.94, power = 0.8)$n)

# And for three groups or a line?
f_squared <- function(r) r / (1 - r)
lobsters <- read.csv("data/CS2-lobsters.csv")
boxes(lobsters, "diet", "weight", "lobsters_box.svg")
print(summary(lm(weight ~ diet, data = lobsters)))
plan("lobsters on three foods, f2 = 0.219", 0.219, 0.05, 0.8, f2_needs(2, 0.219, 0.05, 0.8))

# One sample, and pairs
caught <- read.csv("data/CS1-onesample.csv")$length
one <- abs(mean(caught) - 20) / sd(caught)
plan("fish against 20 mm", one, 0.05, 0.8, t_power(delta = one, power = 0.8, type = "one.sample")$n)
plan("the same, stricter", one, 0.01, 0.9, t_power(delta = one, sig.level = 0.01, power = 0.9, type = "one.sample")$n)
plan("20 pairs, smallest effect", t_power(n = 20, power = 0.8, type = "paired")$delta, 0.05, 0.8, 20)
cortisol <- read.csv("data/CS1-twopaired.csv")
change <- cortisol$cortisol[cortisol$time == "evening"] - cortisol$cortisol[cortisol$time == "morning"]
fall <- abs(mean(change) / sd(change))
plan("cortisol, pairs", fall, 0.01, 0.8, t_power(delta = fall, sig.level = 0.01, power = 0.8, type = "paired")$n)

# Mussels, seizures and a new drug
mussels <- read.csv("data/CS6-shelllength.csv")
boxes(mussels, "location", "length", "mussels_box.svg")
shell <- f_squared(summary(lm(length ~ location, data = mussels))$r.squared)
plan("mussels from five places", shell, 0.05, 0.8, f2_needs(4, shell, 0.05, 0.8))
patients <- read.csv("data/CS6-epilepsy1.csv")
draw(ggplot(patients, aes(age, seizure)) + geom_point(), "epilepsy.svg")
age <- f_squared(summary(lm(seizure ~ age, data = patients))$r.squared)
plan("seizures by age", age, 0.05, 0.9, f2_needs(1, age, 0.05, 0.9))
plan("a drug, sex and age, with interactions", 0.15, 0.05, 0.9, f2_needs(6, 0.15, 0.05, 0.9))
write.csv(plans, "plans.csv", row.names = FALSE)
few <- curves[curves$n %in% c(20, 50, 100), ]
write.csv(data.frame(curve = paste0("d = ", few$effect, ", n = ", few$n), power = few$power), "curves.csv", row.names = FALSE)
print(plans)

# Are these the numbers of the course?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
