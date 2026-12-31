# The lesson in R, written by us: the survival package, as in the course, and plots of ggplot2.
# Run from the lesson's folder, with data/ beside it.
library(survival)
library(ggplot2)
library(patchwork)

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
# The curves that a model expects, one for each new row, drawn from day 0.
expected <- function(model, new, names, legend, xlabel, ylabel, file) {
  s <- survfit(model, new)
  d <- do.call(rbind, lapply(seq_along(names), function(i) data.frame(who = names[i], time = c(0, s$time), survival = c(1, s$surv[, i]))))
  draw(ggplot(d, aes(time, survival, colour = who)) + geom_step() + geom_hline(yintercept = 0.5, colour = "grey40", linetype = "dashed") + scale_colour_manual(values = c("#eb6834", "#1baf7a", "#2a78d6")) + ylim(0, 1) + labs(colour = legend, x = xlabel, y = ylabel), file)
}

# What is a hazard?
t <- seq(0, 20, 0.2)
drawn <- rbind(data.frame(shape = "constant", time = t, hazard = 0.1, total = 0.1 * t), data.frame(shape = "falling", time = t, hazard = 0.4 / (1 + t), total = 0.4 * log(1 + t)), data.frame(shape = "rising", time = t, hazard = 0.02 * t, total = 0.01 * t^2))
draw(ggplot(drawn, aes(time, hazard, colour = shape)) + geom_line() + ggplot(drawn, aes(time, exp(-total), colour = shape)) + geom_line() + labs(y = "survival"), "hazards.svg", 8.2, 3.2)

# Does age change the length of the stay?
stays <- read.csv("data/hospital_stays.csv")
age <- coxph(Surv(time, discharged) ~ age, stays)
print(summary(age))

# How do you read a hazard ratio?
print(100 * (exp(coef(age) * c(1, 10, -10)) - 1))

# Is the model better than none?
print(whole("stay: age", age))

# How do you draw a curve for a number?
ages <- quantile(stays$age, c(0.25, 0.5, 0.75))
expected(age, data.frame(age = ages), as.character(round(ages)), "age", "days", "still in hospital", "ages.svg")
after <- summary(survfit(age, data.frame(age = ages)), times = c(10, 20))$surv
print(after)

# Do age and lost weight matter in lung cancer?
lung <- read.csv("data/lung.csv")
lung <- transform(lung, dead = status - 1, weight_loss = wt.loss)
lung_age <- coxph(Surv(time, dead) ~ age, lung)
lung_weight <- coxph(Surv(time, dead) ~ weight_loss, lung)
lung_both <- coxph(Surv(time, dead) ~ age + weight_loss, lung)
print(summary(lung_both))
print(exp(5 * c(coef(lung_age), coef(lung_weight))))

# Is this the log-rank test again?
surgery <- coxph(Surv(time, discharged) ~ surgery, stays)
print(survdiff(Surv(time, discharged) ~ surgery, stays))
print(summary(surgery))
write.csv(rbind(of_model("stay", age), of_model("lung, alone", lung_age), of_model("lung, alone", lung_weight), of_model("lung, both", lung_both), of_model("stay", surgery)), "coefficients.csv", row.names = FALSE)
write.csv(rbind(whole("stay: age", age), whole("lung: age", lung_age), whole("lung: weight", lung_weight), whole("lung: both", lung_both), whole("stay: surgery", surgery)), "models.csv", row.names = FALSE)
write.csv(data.frame(who = paste0("age ", rep(round(ages), each = 2), ", day ", c(10, 20)), survival = as.vector(after)), "expected.csv", row.names = FALSE)

# Are these the numbers of the course?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
