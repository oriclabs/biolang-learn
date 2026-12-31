# The lesson in R, written by us: the tests of base R and the plots of ggplot2, as in the course.
# Run from the lesson's folder, with data/ beside it.
library(ggplot2)

draw <- function(plot, file, width = 4.8, height = 3.4) {
  svg(file, width = width, height = height)
  print(plot)
  invisible(dev.off())
}
# Two models, one inside the other: does the larger one lower the deviance by more than chance?
compare <- function(what, larger, smaller) {
  a <- anova(smaller, larger, test = "Chisq")
  data.frame(test = what, chi2 = a$Deviance[2], df = a$Df[2], p = a$`Pr(>Chi)`[2])
}
deviances <- function(what, m) {
  a <- anova(m, test = "Chisq")
  data.frame(term = paste0(what, ": ", c("Null", rownames(a)[-1])), df = a$Df, deviance = a$Deviance, df_residual = a$`Resid. Df`, residual_deviance = a$`Resid. Dev`, p_value = a$`Pr(>Chi)`)
}
curve_of <- function(rows, file, at = NULL) {
  fitted <- data.frame(temp = 25:85)
  fitted$share <- predict(glm(cbind(damage, 6 - damage) ~ temp, family = binomial, data = rows), fitted, type = "response")
  p <- ggplot(rows, aes(temp, share)) + geom_point() + geom_line(data = fitted, colour = "blue") + labs(x = "temperature (F)", y = "share of damaged seals")
  draw(if (is.null(at)) p else p + geom_vline(xintercept = at, linetype = "dashed"), file)
}

# What is a deviance?
people <- read.csv("data/diabetes.csv")
full <- glm(test_result ~ glucose * diastolic, family = binomial, data = people)
print(summary(full))

# Is the model better than none?
any_use <- compare("diabetes: against no predictor", full, glm(test_result ~ 1, family = binomial, data = people))
print(any_use)

# Which term does it need?
interaction <- compare("diabetes: the interaction", full, glm(test_result ~ glucose + diastolic, family = binomial, data = people))
print(anova(full, test = "Chisq"))

# Did the temperature matter for the seals?
flights <- read.csv("data/challenger.csv")
flights$share <- flights$damage / 6
curve_of(flights, "seals.svg")
of <- function(f, rows) glm(f, family = binomial, data = rows)
temperature <- compare("seals: temperature", of(cbind(damage, 6 - damage) ~ temp, flights), of(cbind(damage, 6 - damage) ~ 1, flights))
print(temperature)

# And without the flight at 53 degrees?
warm <- flights[flights$temp != 53, ]
curve_of(warm, "seals_warm.svg", 53)
warm_temperature <- compare("seals without 53 F: temperature", of(cbind(damage, 6 - damage) ~ temp, warm), of(cbind(damage, 6 - damage) ~ 1, warm))
print(warm_temperature)

# What do the rats' levers depend on?
rats <- read.csv("data/levers.csv")
rats$wrong <- rats$trials - rats$correct_presses
press <- of(cbind(correct_presses, wrong) ~ stress_type * sex + rat_age, rats)
tests <- rbind(any_use, interaction, temperature, warm_temperature,
  compare("levers: against no predictor", press, of(cbind(correct_presses, wrong) ~ 1, rats)),
  compare("levers: age", press, of(cbind(correct_presses, wrong) ~ stress_type * sex, rats)),
  compare("levers: stress and sex together", press, of(cbind(correct_presses, wrong) ~ stress_type + sex + rat_age, rats)))
write.csv(tests, "tests.csv", row.names = FALSE)
write.csv(rbind(deviances("diabetes", full), deviances("levers", press)), "deviance.csv", row.names = FALSE, na = "")
print(tests)

# Are these the numbers of the course?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
