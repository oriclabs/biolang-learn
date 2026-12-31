# The lesson in R, written by us: the survival package, as in the course, and plots of ggplot2.
# Run from the lesson's folder, with data/ beside it.
library(survival)
library(ggplot2)

draw <- function(plot, file, width = 4.8, height = 3.4) {
  svg(file, width = width, height = height)
  print(plot)
  invisible(dev.off())
}
of_model <- function(what, m) {
  s <- summary(m)
  data.frame(term = paste0(what, ": ", names(coef(m))), estimate = coef(m), hazard_ratio = exp(coef(m)), error = s$coefficients[, "se(coef)"], z = s$coefficients[, "z"], p = s$coefficients[, "Pr(>|z|)"], lower = s$conf.int[, "lower .95"], upper = s$conf.int[, "upper .95"])
}
whole <- function(what, m) {
  s <- summary(m)
  data.frame(model = what, n = m$n, events = m$nevent, concordance = s$concordance[1], concordance_error = s$concordance[2], likelihood_ratio = s$logtest[1], p = s$logtest[3], wald = m$wald.test, score = m$score)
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
named <- function(what, z) data.frame(term = paste0(what, ": ", rownames(z$table)), chi2 = z$table[, "chisq"], df = z$table[, "df"], p = z$table[, "p"])

# What do three predictors say together?
stays <- read.csv("data/hospital_stays.csv")
one <- coxph(Surv(time, discharged) ~ age, stays)
three <- coxph(Surv(time, discharged) ~ age + surgery + weekend_admission, stays)
print(summary(three))

# Does the effect of age depend on surgery?
crossed <- coxph(Surv(time, discharged) ~ age * surgery + weekend_admission, stays)
print(summary(crossed))
print(anova(three, crossed))

# Are the hazards proportional?
tested <- cox.zph(crossed)
print(tested)
r <- residuals(crossed, "schoenfeld")
scatter(as.numeric(rownames(r)), r[, "weekend_admission"], "days", "Schoenfeld residual of weekend admission", TRUE, "steady_weekend.svg")
loglog(Surv(time, discharged) ~ weekend_admission, stays, "weekend", "parallel_weekend.svg")

# Does a discount make people buy sooner?
visits <- read.csv("data/website_purchases.csv")
bought <- coxph(Surv(time, purchased) ~ device * discount, visits)
print(summary(bought))
loglog(Surv(time, purchased) ~ device, visits, "device", "parallel_device.svg")
loglog(Surv(time, purchased) ~ discount, visits, "discount", "parallel_discount.svg")

# When do the penguins hatch?
eggs <- read.csv("data/chicks.csv")
hatch <- coxph(Surv(time, hatched) ~ temperature + mass + parent_experience, eggs)
print(summary(hatch))
alone <- residuals(coxph(Surv(time, hatched) ~ 1, eggs))
scatter(eggs$temperature, alone, "temperature", "martingale residual without predictors", FALSE, "linear_temperature.svg")
scatter(eggs$mass, alone, "mass", "martingale residual without predictors", FALSE, "linear_mass.svg")
# BioLang names a level after its column, as R does.
write.csv(rbind(of_model("three", three), of_model("crossed", crossed), of_model("website", bought), of_model("penguins", hatch)), "coefficients.csv", row.names = FALSE)
write.csv(rbind(whole("age", one), whole("three", three), whole("crossed", crossed), whole("website", bought), whole("penguins", hatch)), "models.csv", row.names = FALSE)
write.csv(rbind(named("crossed", tested), named("website", cox.zph(bought)), named("penguins", cox.zph(hatch))), "proportional.csv", row.names = FALSE)

# Are these the numbers of the course?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
