# The lesson in R, written by us: the tests of base R and the plots of ggplot2, as in the course.
# Run from the lesson's folder, with data/ beside it.
library(ggplot2)
library(patchwork)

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
nb <- MASS::glm.nb
dark <- c("#1B9E77", "#D95F02", "#7570B3")
scatter <- function(m) sum(residuals(m, "pearson")^2) / m$df.residual

# How many parasites does a fish have?
fish <- read.csv("data/parasites.csv")
draw(ggplot(fish, aes(fish_length, parasite_count, colour = lake)) + geom_point() + scale_colour_manual(values = dark) + labs(x = "length of the fish (cm)", y = "parasites"), "parasites.svg")
draw(ggplot(fish, aes(lake, parasite_count)) + geom_violin() + geom_jitter(width = 0.2) + labs(y = "parasites"), "parasites_lakes.svg")

# Does a Poisson model do?
plain <- glm(parasite_count ~ lake * fish_length, family = poisson, data = fish)
print(scatter(plain))

# What does the negative binomial model change?
wide <- nb(parasite_count ~ lake * fish_length, data = fish)
print(summary(wide))
curves <- function(m, title, file) {
  grid <- expand.grid(fish_length = seq(10, 40, 0.3), lake = c("A", "B", "C"))
  grid$fit <- predict(m, grid, type = "response")
  draw(ggplot(fish, aes(fish_length, parasite_count, colour = lake)) + geom_point() + geom_line(aes(y = fit), grid) + scale_colour_manual(values = dark) +
    labs(title = title, x = "length of the fish (cm)", y = "parasites"), file)
}
curves(plain, "Poisson", "parasites_poisson.svg")
curves(wide, "negative binomial", "parasites_negative.svg")

# Which terms does it need?
added <- nb(parasite_count ~ lake + fish_length, data = fish)
print(anova(added, wide))
steps <- suppressWarnings(anova(wide, test = "Chisq"))
print(steps)

# Does the treatment stop the bacteria?
dishes <- read.csv("data/bacteria.csv")
colonies <- nb(colony_count ~ treatment + incubation_time, data = dishes)
grid <- expand.grid(incubation_time = seq(12, 24, 0.12), treatment = c("control", "high", "low"))
grid$fit <- predict(colonies, grid, type = "response")
draw(ggplot(dishes, aes(incubation_time, colony_count, colour = treatment)) + geom_point() + geom_line(aes(y = fit), grid) + scale_colour_manual(values = dark) + labs(x = "hours", y = "colonies"), "bacteria.svg")
print(anova(nb(colony_count ~ 1, data = dishes), colonies))

# Why does no model fit the Galapagos plants?
plants <- read.csv("data/galapagos.csv")
some <- plants[plants$endemics > 0, ]
some$log_endemics <- log(some$endemics)
some$log_species <- log(some$species)
e <- data.frame(endemics = seq(0, 95, 0.95))
l <- data.frame(log_endemics = seq(0, log(95), length.out = 101))
panel <- function(rows, x, y, title, m, at) {
  at$fit <- predict(m, at, type = "response")
  ggplot(rows, aes(.data[[x]], .data[[y]])) + geom_point() + geom_line(aes(y = fit), at, colour = "blue") + labs(title = title, x = x, y = y)
}
power <- nb(species ~ log_endemics, data = some)
draw(panel(plants, "endemics", "species", "Poisson", glm(species ~ endemics, family = poisson, data = plants), e) + panel(plants, "endemics", "species", "negative binomial", nb(species ~ endemics, data = plants), e) +
  panel(some, "log_endemics", "log_species", "line through the logarithms", lm(log_species ~ log_endemics, data = some), l) + panel(some, "log_endemics", "species", "negative binomial of the log", power, l) +
  plot_annotation(tag_levels = "A"), "galapagos.svg", 7, 5.6)
print(c(AIC(nb(species ~ endemics, data = some)), AIC(power)))
whole_nb <- function(what, m) data.frame(model = what, theta = m$theta, deviance = m$deviance, df = m$df.residual, null_deviance = m$null.deviance, aic = AIC(m))
write.csv(rbind(of_model("fish, Poisson", plain), of_model("fish", wide), of_model("fish, additive", added), of_model("bacteria", colonies), of_model("plants, logarithm", power)), "coefficients.csv", row.names = FALSE)
write.csv(rbind(whole_nb("fish", wide), whole_nb("fish, additive", added), whole_nb("bacteria", colonies), whole_nb("plants, logarithm", power)), "models.csv", row.names = FALSE)
write.csv(data.frame(term = c("Null", rownames(steps)[-1]), df = steps$Df, deviance = steps$Deviance, df_residual = steps$`Resid. Df`, residual_deviance = steps$`Resid. Dev`, p_value = steps$`Pr(>Chi)`), "deviance.csv", row.names = FALSE, na = "")

# Are these the numbers of the course?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
