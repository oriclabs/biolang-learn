# The lesson in R, written by us: the tests of base R and the plots of ggplot2, as in the course.
# Run from the lesson's folder, with data/ beside it.
library(ggplot2)
library(car)

draw <- function(plot, file, width = 4.8, height = 3.4) {
  svg(file, width = width, height = height)
  print(plot)
  invisible(dev.off())
}
cook <- function(m, file) {
  d <- data.frame(n = seq_along(cooks.distance(m)), cook = cooks.distance(m))
  draw(ggplot(d, aes(n, cook)) + geom_segment(aes(xend = n, yend = 0)) + geom_point() + labs(x = "observation", y = "Cook's distance"), file)
  d$cook
}
inflation <- function(what, m) {
  v <- vif(m, type = "terms")
  if (is.matrix(v)) v <- v[, 1]
  data.frame(term = paste0(what, ": ", names(v)), vif = unname(v))
}

# What must hold for a generalised linear model?
people <- read.csv("data/diabetes.csv")
print(table(people$test_result))

# Does anybody pull the model over?
full <- glm(test_result ~ glucose * diastolic, family = binomial, data = people)
far <- cook(full, "diabetes_cook.svg")
print(max(far))

# Do the predictors say the same thing?
crossed <- inflation("diabetes, crossed", full)
added <- inflation("diabetes", glm(test_result ~ glucose + diastolic, family = binomial, data = people))
print(rbind(crossed, added))

# Are the rats' levers sound?
rats <- read.csv("data/levers.csv")
press <- glm(cbind(correct_presses, trials - correct_presses) ~ stress_type * sex + rat_age, family = binomial, data = rats)
rats_far <- cook(press, "levers_cook.svg")
levers <- inflation("levers", press)
print(levers)

# Can the seeds be modelled?
seeds <- read.csv("data/seeds.csv")
seeds$share <- seeds$germinated / seeds$total_seeds
seeds$watering <- factor(seeds$watering_freq, c("low", "medium", "high"))
draw(ggplot(seeds, aes(watering, share, colour = light_condition)) + geom_point() + facet_wrap(~ paste("greenhouse", greenhouse)) + scale_colour_manual(values = c("#1B9E77", "#D95F02")) +
  labs(x = "watering", y = "share of seeds that germinated"), "seeds.svg", 7)
seeds$house <- paste0("g", seeds$greenhouse)
without <- glm(cbind(germinated, not_germinated) ~ light_condition * watering_freq, family = binomial, data = seeds)
sown <- glm(cbind(germinated, not_germinated) ~ light_condition * watering_freq + house, family = binomial, data = seeds)
judge <- function(name, m) {
  pearson <- sum(residuals(m, "pearson")^2)
  data.frame(model = name, deviance = m$deviance, df = m$df.residual, aic = AIC(m), pearson = pearson, scatter = pearson / m$df.residual, fit_p = pchisq(m$deviance, m$df.residual, lower.tail = FALSE))
}
sowings <- rbind(judge("light_condition*watering_freq", without), judge("light_condition*watering_freq+house", sown))
print(sowings)
seeds_far <- cook(sown, "seeds_cook.svg")
all <- list(diabetes = far, levers = rats_far, seeds = seeds_far)
write.csv(data.frame(model = names(all), largest = sapply(all, max), row = sapply(all, which.max)), "influence.csv", row.names = FALSE)
write.csv(rbind(crossed, added, levers, inflation("seeds", sown)), "inflation.csv", row.names = FALSE)
write.csv(sowings, "seeds_models.csv", row.names = FALSE)

# Are these the numbers of the course?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
