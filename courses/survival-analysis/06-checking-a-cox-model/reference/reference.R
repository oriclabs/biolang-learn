# The lesson in R, written by us: the survival package, as in the course, and plots of ggplot2.
# Run from the lesson's folder, with data/ beside it.
library(survival)
library(ggplot2)

draw <- function(plot, file, width = 4.8, height = 3.4) {
  svg(file, width = width, height = height)
  print(plot)
  invisible(dev.off())
}
# A fitted curve as a table, a row for each time.
steps_of <- function(s) {
  group <- if (is.null(s$strata)) "all" else rep(sub("^[^=]*=", "", names(s$strata)), s$strata)
  data.frame(group = group, time = s$time, at_risk = s$n.risk, events = s$n.event, censored = s$n.censor, survival = s$surv, std_error = s$surv * s$std.err, lower = s$lower, upper = s$upper)
}
# Points with a smooth trend through them.
scatter <- function(x, y, xlabel, ylabel, zero, file) {
  p <- ggplot(data.frame(x = x, y = y), aes(x, y)) + geom_point() + geom_line(data = as.data.frame(lowess(x, y)), colour = "blue") + labs(x = xlabel, y = ylabel)
  draw(if (zero) p + geom_hline(yintercept = 0, colour = "red", linetype = "dashed") else p, file)
}
# log(-log(survival)) against the logarithm of time: parallel steps speak for proportional hazards.
loglog <- function(formula, rows, name, file) {
  k <- steps_of(survfit(formula, rows))
  k <- k[k$survival > 0 & k$survival < 1, ]
  draw(ggplot(k, aes(time, log(-log(survival)), colour = group)) + geom_step() + scale_x_log10() + labs(colour = name), file)
}
stays <- read.csv("data/hospital_stays.csv")
without <- "martingale residual without predictors"

# How often does the model get the order right?
age <- coxph(Surv(time, discharged) ~ age, stays)
print(summary(age)$concordance)

# Is the effect of age a straight line?
scatter(stays$age, residuals(coxph(Surv(time, discharged) ~ 1, stays)), "age", without, FALSE, "linear_age.svg")

# Do the curves of the groups keep their distance?
loglog(Surv(time, discharged) ~ surgery, stays, "surgery", "parallel_surgery.svg")
loglog(Surv(time, discharged) ~ age, subset(stays, age %% 5 == 0), "age", "parallel_age.svg")

# Does the effect of age change with time?
residual <- residuals(age, "schoenfeld")
scatter(as.numeric(names(residual)), residual, "days", "Schoenfeld residual of age", TRUE, "steady_age.svg")

# Is there a test for that?
tested <- cox.zph(age)
print(tested)
operated <- cox.zph(coxph(Surv(time, discharged) ~ surgery, stays))
print(operated)

# Which model of the lung cancer patients is best?
lung <- read.csv("data/lung.csv")
lung <- transform(lung, dead = status - 1, weight_loss = wt.loss)
models <- list(age = coxph(Surv(time, dead) ~ age, lung), weight = coxph(Surv(time, dead) ~ weight_loss, lung), both = coxph(Surv(time, dead) ~ age + weight_loss, lung))
judged <- do.call(rbind, lapply(names(models), function(n) {
  s <- summary(models[[n]])
  data.frame(model = n, n = s$n, concordance = s$concordance[1], concordance_error = s$concordance[2], likelihood_ratio = s$logtest[1], p = s$logtest[3])
}))
print(judged)

# What do its residuals say?
weighed <- lung[!is.na(lung$weight_loss), ]
scatter(lung$age, residuals(coxph(Surv(time, dead) ~ 1, lung)), "age", without, FALSE, "linear_lung_age.svg")
scatter(weighed$weight_loss, residuals(coxph(Surv(time, dead) ~ 1, weighed)), "weight loss", without, FALSE, "linear_lung_weight.svg")
both <- residuals(models$both, "schoenfeld")
at <- as.numeric(rownames(both))
scatter(at, both[, "age"], "days", "Schoenfeld residual of age", TRUE, "steady_lung_age.svg")
scatter(at, both[, "weight_loss"], "days", "Schoenfeld residual of the weight loss", TRUE, "steady_lung_weight.svg")
named <- function(what, z) data.frame(term = paste0(what, ": ", rownames(z$table)), chi2 = z$table[, "chisq"], df = z$table[, "df"], p = z$table[, "p"])
write.csv(judged, "models.csv", row.names = FALSE)
write.csv(rbind(named("stay", tested)[1, ], named("stay", operated)[1, ], named("lung", cox.zph(models$both))), "proportional.csv", row.names = FALSE)
write.csv(data.frame(what = c("stay: age", "lung: age", "lung: weight loss"), mean = c(mean(residual), colMeans(both)), largest = c(max(residual), apply(both, 2, max))), "residuals.csv", row.names = FALSE)

# Are these the numbers of the course?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
