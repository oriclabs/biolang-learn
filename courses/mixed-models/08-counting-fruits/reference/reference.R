# The lesson in R, written by us: the lme4 package, as in the course, and plots of ggplot2.
# Run from the lesson's folder, with data/ beside it.
library(lme4)
library(ggplot2)

draw <- function(plot, file, width = 4.8, height = 3.4) {
  svg(file, width = width, height = height)
  print(plot)
  invisible(dev.off())
}

rows_of <- function(what, m) {
  s <- coef(summary(m))
  data.frame(term = paste0(what, ": ", rownames(s)), estimate = s[, 1], error = s[, 2], z = s[, 3])
}
spread_of <- function(what, m) {
  v <- as.data.frame(VarCorr(m))
  data.frame(term = paste0(what, ": ", v$grp), variance = v$vcov, sd = v$sdcor)
}

# What is wrong with a straight line?
plants <- transform(read.csv("data/Arabidopsis.csv"), fruits = total.fruits, gen = factor(gen))
draw(ggplot(plants, aes(fruits)) + geom_histogram(binwidth = 5) + labs(x = "fruits of a plant", y = "plants"), "fruits.svg")
straight <- lmer(fruits ~ nutrient + amd + (1 | popu) + (1 | gen), plants)
print(summary(straight))
print(range(fitted(straight)))

# How does a model count?
# lme4 takes the errors from small differences of the likelihood, and for the negative binomial they depend on this
# tolerance: 1e-7 (the usual one) and 1e-10 give 0.209 for the intercept, 1e-9 gives 0.049 and 1e-12 gives 0.157.
# The curvature of the likelihood, worked out separately, gives 0.2093, so 1e-10 is used here.
finer <- glmerControl(tolPwrss = 1e-10)
counts <- glmer(fruits ~ nutrient + amd + (1 | popu) + (1 | gen), plants, family = poisson, control = finer)
print(summary(counts))
print(exp(c(7, 1) * fixef(counts)[-1]))

# Do the plants differ more than chance allows?
scatter <- function(m, room) sum((plants$fruits - fitted(m))^2 / room(fitted(m))) / (nrow(plants) - attr(logLik(m), "df"))
by_poisson <- scatter(counts, function(v) v)
print(by_poisson)

# What if the counts may scatter more?
# glmer.nb() finds the size and glmer() the rest, with the errors from the curvature of the likelihood.
at_size <- function(size) glmer(fruits ~ nutrient + amd + (1 | popu) + (1 | gen), plants, family = MASS::negative.binomial(size), control = finer)
size <- optimize(function(size) as.numeric(logLik(at_size(size))), c(0.4, 0.7), maximum = TRUE, tol = 1e-6)$maximum
loose <- at_size(size)
print(summary(loose))
by_negative <- sum((plants$fruits - fitted(loose))^2 / (fitted(loose) + fitted(loose)^2 / size)) / (nrow(plants) - 6)
print(c(size, by_negative))

# How many plants without fruit does each model expect?
models <- data.frame(model = c("observed", "Poisson", "negative binomial"), without_fruit = c(sum(plants$fruits == 0), sum(dpois(0, fitted(counts))), sum(dnbinom(0, size = size, mu = fitted(loose)))))
print(models)
k <- 0:60
expected <- data.frame(fruits = k, share = c(sapply(k, function(k) mean(dpois(k, fitted(counts)))), sapply(k, function(k) mean(dnbinom(k, size = size, mu = fitted(loose))))), model = rep(c("Poisson", "negative binomial"), each = 61))
found <- data.frame(fruits = k, share = sapply(k, function(k) mean(plants$fruits == k)))
draw(ggplot(expected, aes(fruits, share)) + geom_col(data = found, fill = "#c9c8c2") + geom_line(aes(colour = model), linewidth = 1) + labs(y = "share of the plants"), "expected.svg")
write.csv(rbind(rows_of("straight", straight), rows_of("Poisson", counts), rows_of("negative binomial", loose)), "fixed.csv", row.names = FALSE)
write.csv(rbind(spread_of("Poisson", counts), spread_of("negative binomial", loose)), "spread.csv", row.names = FALSE)
log_loose <- as.numeric(logLik(loose))
write.csv(data.frame(model = c("Poisson", "negative binomial"), aic = c(AIC(counts), -2 * log_loose + 2 * 6), log_likelihood = c(logLik(counts), log_loose), scatter = c(by_poisson, by_negative), size = c(NA, size)), "fits.csv", row.names = FALSE, na = "")
write.csv(models, "without_fruit.csv", row.names = FALSE)

# Why are our errors larger than the course's?
print(coef(summary(glmer.nb(fruits ~ nutrient + amd + (1 | popu) + (1 | gen), plants))))

# Are these the numbers of the course?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
