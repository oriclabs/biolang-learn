# The lesson in R, written by us: the survival package, as in the course, and plots of ggplot2.
# Run from the lesson's folder, with data/ beside it.
library(survival)
library(ggplot2)

draw <- function(plot, file, width = 4.8, height = 3.4) {
  svg(file, width = width, height = height)
  print(plot)
  invisible(dev.off())
}
# The curves that a model expects, one for each new row, drawn from day 0.
expected <- function(model, new, names, legend, xlabel, ylabel, file) {
  s <- survfit(model, new)
  d <- do.call(rbind, lapply(seq_along(names), function(i) data.frame(who = names[i], time = c(0, s$time), survival = c(1, s$surv[, i]))))
  draw(ggplot(d, aes(time, survival, colour = who)) + geom_step() + geom_hline(yintercept = 0.5, colour = "grey40", linetype = "dashed") + scale_colour_manual(values = c("#eb6834", "#1baf7a", "#2a78d6")) + ylim(0, 1) + labs(colour = legend, x = xlabel, y = ylabel), file)
}

# How do you read each hazard ratio?
stays <- read.csv("data/hospital_stays.csv")
m <- coxph(Surv(time, discharged) ~ age * surgery + weekend_admission, stays)
b <- coef(m)
print(100 * (exp(b) - 1))

# What does surgery do in a model with an interaction?
ages <- c(0, 40, 60, 80)
at_ages <- exp(b[["surgery"]] + b[["age:surgery"]] * ages)
print(at_ages)

# How good is the model as a whole?
print(summary(m)$logtest)
print(summary(m)$concordance)

# How risky is a new patient compared with others?
new <- data.frame(age = c(50, 70, 90), surgery = c(1, 1, 0), weekend_admission = c(1, 0, 1))
who <- c("50, surgery", "70, surgery", "90, no surgery")
expects <- function(names, m, new) {
  t <- summary(survfit(m, new))$table
  data.frame(who = names, risk = predict(m, new, type = "risk"), median = t[, "median"], lower = t[, "0.95LCL"], upper = t[, "0.95UCL"])
}
risks <- expects(who, m, new)
print(risks)

# How likely is it that they are still there?
days <- c(20, 40, 60)
s <- summary(survfit(m, new), times = days)
later <- data.frame(who = paste0(rep(who, each = 3), ", day ", days), survival = as.vector(s$surv), lower = as.vector(s$lower), upper = as.vector(s$upper))
print(later)
expected(m, new, who, "patient", "days", "still in hospital", "patients.svg")

# When do two new eggs hatch?
eggs <- read.csv("data/chicks.csv")
hatch <- coxph(Surv(time, hatched) ~ temperature + mass + parent_experience, eggs)
print(summary(hatch))
nest <- data.frame(temperature = c(16, 12), mass = c(56, 50), parent_experience = c("experienced", "first-time"))
chicks <- expects(c("egg 1", "egg 2"), hatch, nest)
print(chicks)
expected(hatch, nest, c("experienced, 16 degrees", "first-time, 12 degrees"), "egg", "days", "not hatched", "eggs.svg")
print(sapply(eggs[, c("temperature", "mass")], range))

# Does the discount work better on laptops?
visits <- read.csv("data/website_purchases.csv")
bought <- coef(coxph(Surv(time, purchased) ~ device * discount, visits))
offers <- unname(exp(-c(bought[2], bought[2] + bought[3])))
print(offers)
write.csv(data.frame(what = c(paste0("stay: ", names(b)), paste("surgery at", ages), "discount, desktop", "discount, mobile"), ratio = c(exp(b), at_ages, offers)), "ratios.csv", row.names = FALSE)
write.csv(rbind(risks, chicks), "expected.csv", row.names = FALSE, na = "")
write.csv(later, "later.csv", row.names = FALSE)

# Are these the numbers of the course?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
