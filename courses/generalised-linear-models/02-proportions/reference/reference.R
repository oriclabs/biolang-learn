# The lesson in R, written by us: the tests of base R and the plots of ggplot2, as in the course.
# Run from the lesson's folder, with data/ beside it.
library(ggplot2)

draw <- function(plot, file, width = 4.8, height = 3.4) {
  svg(file, width = width, height = height)
  print(plot)
  invisible(dev.off())
}
# The coefficients of a model as rows, and the numbers that describe it as a whole.
of_model <- function(what, m) {
  s <- summary(m)$coefficients
  data.frame(term = paste0(what, ": ", rownames(s)), estimate = s[, 1], error = s[, 2], z = s[, 3], p = s[, 4])
}
whole <- function(what, m) data.frame(model = what, deviance = m$deviance, df = m$df.residual, null_deviance = m$null.deviance, aic = m$aic)
dark <- c("#1B9E77", "#D95F02", "#7570B3", "#E7298A")

# When did the seals of the shuttle fail?
flights <- read.csv("data/challenger.csv")
flights$intact <- 6 - flights$damage
flights$share <- flights$damage / 6
draw(ggplot(flights, aes(temp, share)) + geom_point() + labs(x = "temperature (F)", y = "share of damaged seals"), "seals.svg")

# How does the model know how many there were?
seals <- glm(cbind(damage, intact) ~ temp, family = binomial, data = flights)
print(summary(seals))

# What was to be expected at 31 degrees?
cold <- data.frame(temp = 25:85)
p <- predict(seals, cold, se.fit = TRUE)
cold <- data.frame(temp = cold$temp, fit = plogis(p$fit), link = p$fit, link_error = p$se.fit)
draw(ggplot(cold, aes(temp, fit)) + geom_line(colour = "blue") + geom_point(aes(y = share), flights) + geom_vline(xintercept = 31, linetype = "dashed") +
  labs(x = "temperature (F)", y = "share of damaged seals"), "seals_curve.svg")
print(cold[cold$temp == 31, ])

# Which rats press the right lever?
rats <- read.csv("data/levers.csv")
rats$group <- paste(rats$sex, rats$stress_type, sep = ", ")
draw(ggplot(rats, aes(rat_age, prop_correct, colour = sex)) + geom_point() + facet_wrap(~ stress_type) + scale_colour_manual(values = dark) + labs(x = "age (weeks)", y = "share of correct presses"), "levers.svg", 6.4)
press <- glm(cbind(correct_presses, trials - correct_presses) ~ stress_type * sex + rat_age, family = binomial, data = rats)
print(summary(press))
grid <- expand.grid(sex = c("female", "male"), stress_type = c("control", "stressed"), rat_age = seq(9, 15, length.out = 100), stringsAsFactors = FALSE)
grid$group <- paste(grid$sex, grid$stress_type, sep = ", ")
grid$fit <- predict(press, grid, type = "response")
draw(ggplot(rats, aes(rat_age, prop_correct, colour = group)) + geom_point() + geom_line(aes(y = fit), grid) + scale_colour_manual(values = dark) + labs(x = "age (weeks)", y = "share of correct presses"), "levers_curves.svg", 5.6)

# What does the growth factor do to stem cells?
plates <- read.csv("data/stemcells.csv")
draw(ggplot(plates, aes(time_in_culture, prop_marker_positive, colour = growth_factor_conc)) + geom_point() + scale_colour_manual(values = dark) + labs(x = "days in culture", y = "share of cells with the marker"), "stemcells.svg", 5.6)
plates$growth_factor_conc <- relevel(factor(plates$growth_factor_conc), "low")
cells <- glm(cbind(marker_positive_cells, total_cells - marker_positive_cells) ~ growth_factor_conc + time_in_culture, family = binomial, data = plates)
print(summary(cells))
write.csv(rbind(of_model("seals", seals), of_model("levers", press), of_model("stem cells", cells)), "coefficients.csv", row.names = FALSE)
write.csv(rbind(whole("seals", seals), whole("levers", press), whole("stem cells", cells)), "models.csv", row.names = FALSE)
write.csv(cold[cold$temp %in% c(31, 53, 70), ], "predicted.csv", row.names = FALSE)

# Are these the numbers of the course?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
