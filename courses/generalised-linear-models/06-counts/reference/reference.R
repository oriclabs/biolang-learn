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
judge <- function(what, m) {
  pearson <- sum(residuals(m, "pearson")^2)
  chi2 <- m$null.deviance - m$deviance
  data.frame(model = what, deviance = m$deviance, df = m$df.residual, fit_p = pchisq(m$deviance, m$df.residual, lower.tail = FALSE), pearson = pearson,
    scatter = pearson / m$df.residual, chi2 = chi2, p = pchisq(chi2, 1, lower.tail = FALSE))
}

# Do larger islands have more species?
islands <- read.csv("data/islands.csv")
draw(ggplot(islands, aes(area, species)) + geom_point(), "islands.svg")

# How does a model of counts work?
kinds <- glm(species ~ area, family = poisson, data = islands)
print(summary(kinds))

# What does the curve look like?
grown <- data.frame(area = 10:50)
grown$species <- predict(kinds, grown, type = "response")
draw(ggplot(islands, aes(area, species)) + geom_point() + geom_line(data = grown, colour = "blue"), "islands_curve.svg")

# Is the scatter that of a Poisson distribution?
print(judge("islands", kinds))
print(max(cooks.distance(kinds)))

# Did the seat belt law save lives?
belts <- read.csv("data/seatbelts.csv")
belts$belt_law <- factor(ifelse(belts$law == 1, "after", "before"), c("before", "after"))
draw(ggplot(belts, aes(belt_law, casualties)) + geom_boxplot() + geom_jitter(width = 0.2) + labs(x = "the seat belt law"), "belts_law.svg")
drop <- glm(casualties ~ year, family = poisson, data = belts)
trend <- data.frame(year = 1969:1985)
trend$casualties <- predict(drop, trend, type = "response")
draw(ggplot(belts, aes(year, casualties)) + geom_point() + geom_line(data = trend, colour = "blue"), "belts_curve.svg")

# Can you believe that model?
print(judge("belts", drop))
write.csv(rbind(of_model("islands", kinds), of_model("belts", drop)), "coefficients.csv", row.names = FALSE)
write.csv(rbind(judge("islands", kinds), judge("belts", drop)), "fit.csv", row.names = FALSE)

# Are these the numbers of the course?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
