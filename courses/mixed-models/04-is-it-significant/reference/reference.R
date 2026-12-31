# The lesson in R, written by us: the lme4 package, as in the course, and plots of ggplot2.
# Run from the lesson's folder, with data/ beside it.
library(lmerTest)
library(ggplot2)

draw <- function(plot, file, width = 4.8, height = 3.4) {
  svg(file, width = width, height = height)
  print(plot)
  invisible(dev.off())
}
# The likelihood ratio test of a model against a smaller one, both fitted by maximum likelihood.
compare <- function(what, large, small) {
  a <- logLik(large)
  b <- logLik(small)
  chi2 <- max(0, 2 * (as.numeric(a) - as.numeric(b)))
  df <- attr(a, "df") - attr(b, "df")
  data.frame(test = what, chi2 = chi2, df = df, p = pchisq(chi2, df, lower.tail = FALSE))
}

# Is the model better than none?
sleep <- transform(read.csv("data/sleepstudy.csv"), Subject = factor(Subject))
fit <- function(formula, data = sleep) lmer(formula, data, REML = FALSE, control = lmerControl(optimizer = "bobyqa"))
full <- fit(Reaction ~ Days + (1 + Days | Subject))
whole <- compare("sleep: the whole model", full, lm(Reaction ~ 1, sleep))
print(whole)

# Is the slope real? A likelihood ratio test
no_days <- fit(Reaction ~ 1 + (1 + Days | Subject))
days <- compare("sleep: days", full, no_days)
print(days)

# What do estimated degrees of freedom say?
f_rows <- function(what, m) {
  a <- anova(m)
  data.frame(test = paste0(what, ": ", rownames(a)), F = a[, "F value"], df = a[, "DenDF"], p = a[, "Pr(>F)"])
}
model <- lmer(Reaction ~ Days + (1 + Days | Subject), sleep)
print(anova(model))

# May a t be read as a z?
print(2 * pnorm(6.771, lower.tail = FALSE))

# What does chance alone do? The bootstrap
# With 100 rounds here, for the time it takes; pbkrtest::PBmodcomp() does the same.
bootstrap <- function(large, small, rounds = 100) {
  chi2 <- function(a, b) 2 * (as.numeric(logLik(a)) - as.numeric(logLik(b)))
  seen <- chi2(large, small)
  made <- simulate(small, rounds, seed = 20)
  more <- sum(sapply(made, function(y) chi2(refit(large, y), refit(small, y)) >= seen))
  (more + 1) / (rounds + 1)
}
quiet <- function(x) suppressMessages(suppressWarnings(x))
print(quiet(bootstrap(full, no_days)))

# Do people differ in their slopes?
same_slope <- fit(Reaction ~ Days + (1 | Subject))
slopes <- compare("sleep: slopes of the persons", full, same_slope)
print(slopes)
print(quiet(bootstrap(full, same_slope)))

# Which effects do the dragons need?
dragons <- read.csv("data/dragons.csv")
both <- fit(intelligence ~ wingspan * scales + (1 + wingspan | mountain), dragons)
added <- fit(intelligence ~ wingspan + scales + (1 + wingspan | mountain), dragons)
smaller <- list(
  scales = fit(intelligence ~ wingspan + (1 + wingspan | mountain), dragons), wingspan = fit(intelligence ~ scales + (1 + wingspan | mountain), dragons),
  heights = fit(intelligence ~ wingspan * scales + (0 + wingspan | mountain), dragons), slopes = fit(intelligence ~ wingspan * scales + (1 | mountain), dragons)
)
tests <- rbind(
  whole, days, slopes, compare("dragons: the whole model", both, lm(intelligence ~ 1, dragons)), compare("dragons: interaction", both, added),
  compare("dragons: scales", added, smaller$scales), compare("dragons: wingspan", added, smaller$wingspan),
  compare("dragons: heights of the ranges", both, smaller$heights), compare("dragons: slopes of the ranges", both, smaller$slopes)
)
print(tests)
f_tests <- rbind(f_rows("sleep", model), f_rows("dragons", lmer(intelligence ~ wingspan * scales + (1 + wingspan | mountain), dragons, control = lmerControl(optimizer = "bobyqa"))))
f_tests$test <- c("sleep: days", "dragons: wingspan", "dragons: scales", "dragons: interaction")
print(f_tests)
drawn <- lmer(intelligence ~ wingspan + scales + (1 + wingspan | mountain), dragons)
draw(ggplot(dragons, aes(wingspan, intelligence, colour = scales)) + geom_point(size = 1) + geom_line(aes(y = fitted(drawn))) + facet_wrap(~mountain, ncol = 5), "lines.svg", 7.6, 2.6)

# Does the bootstrap agree?
print(quiet(c(interaction = bootstrap(both, added), scales = bootstrap(added, smaller$scales), wingspan = bootstrap(added, smaller$wingspan), heights = bootstrap(both, smaller$heights), slopes = bootstrap(both, smaller$slopes))))
write.csv(tests, "tests.csv", row.names = FALSE)
write.csv(f_tests, "f_tests.csv", row.names = FALSE)

# Why do some digits differ from the course?
print(anova(lmer(intelligence ~ wingspan * scales + (1 + wingspan | mountain), dragons)))

# Are these the numbers of the course?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
