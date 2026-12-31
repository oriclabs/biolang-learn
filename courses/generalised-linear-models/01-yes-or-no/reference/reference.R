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
# The four pictures that tell whether a model may be trusted, as ggResidpanel's resid_panel() arranges them.
diagnose <- function(model, smooth, file) {
  d <- data.frame(fitted = fitted(model), residual = resid(model), root = sqrt(abs(rstandard(model))), cook = cooks.distance(model), n = seq_along(resid(model)))
  trend <- function(y) if (smooth) geom_line(aes(x, y), as.data.frame(lowess(d$fitted, y)), colour = "red", inherit.aes = FALSE)
  draw(
    ggplot(d, aes(fitted, residual)) + geom_point() + geom_hline(yintercept = 0, colour = "blue") + trend(d$residual) +
      labs(title = "Residual plot", x = "predicted values", y = "residuals") +
    ggplot(d, aes(sample = residual)) + stat_qq() + stat_qq_line(colour = "blue") +
      labs(title = "Q-Q plot", x = "theoretical quantiles", y = "sample quantiles") +
    ggplot(d, aes(fitted, root)) + geom_point() + trend(d$root) +
      labs(title = "Location-scale plot", x = "predicted values", y = "root of |standardized residuals|") +
    ggplot(d, aes(n, cook)) + geom_segment(aes(xend = n, yend = 0)) + geom_point() +
      labs(title = "Cook's distance", x = "observation", y = "Cook's distance") + plot_layout(ncol = 2),
    file, 6.4, 5.2)
}
dark <- c("#1B9E77", "#D95F02", "#7570B3")

# Which finches have a pointed beak?
finches <- read.csv("data/finches_early.csv")
finches$beak <- ifelse(finches$pointed_beak == 1, "pointed", "blunt")
draw(ggplot(finches, aes(beak, blength)) + geom_boxplot() + labs(y = "beak length (mm)"), "beak_box.svg")
points <- ggplot(finches, aes(blength, pointed_beak)) + geom_point() + labs(x = "beak length (mm)")
draw(points, "beak_points.svg")

# Why not a straight line?
line <- lm(pointed_beak ~ blength, data = finches)
draw(points + geom_smooth(method = "lm", se = FALSE), "beak_line.svg")
diagnose(line, TRUE, "beak_diagnostics.svg")

# How does the logistic model do it?
beaks <- glm(pointed_beak ~ blength, family = binomial, data = finches)
print(summary(beaks))

# What do the coefficients say?
print(plogis(predict(beaks, data.frame(blength = c(15, 10)))))
print(exp(coef(beaks)))
finches$fitted <- fitted(beaks)
draw(ggplot(finches, aes(blength, pointed_beak)) + geom_point() + geom_line(aes(y = fitted), linetype = "dashed", colour = "blue") + geom_point(aes(y = fitted), colour = "blue", alpha = 0.5) +
  labs(x = "beak length (mm)", y = "probability"), "beak_curve.svg")

# Does one bird decide it all?
d <- data.frame(n = seq_len(nrow(finches)), cook = cooks.distance(beaks))
draw(ggplot(d, aes(n, cook)) + geom_segment(aes(xend = n, yend = 0)) + geom_point() + labs(x = "observation", y = "Cook's distance"), "beak_cook.svg")

# Who has diabetes?
people <- read.csv("data/diabetes.csv")
people$result <- ifelse(people$test_result == 1, "positive", "negative")
draw(ggplot(people, aes(result, glucose)) + geom_boxplot(), "diabetes_box.svg")
draw(ggplot(people, aes(glucose, test_result)) + geom_point(), "diabetes_points.svg")
sugar <- glm(test_result ~ glucose, family = binomial, data = people)
print(predict(sugar, data.frame(glucose = 150), type = "response"))

# Where do aphids sit?
roses <- read.csv("data/aphids.csv")
roses$aphids <- ifelse(roses$aphids_present == 1, "present", "absent")
draw(ggplot(roses, aes(aphids, buds, colour = cultivar)) + geom_jitter(width = 0.3, height = 0.2) + scale_colour_manual(values = dark), "aphids.svg")
both <- glm(aphids_present ~ buds + cultivar, family = binomial, data = roses)
crossed <- glm(aphids_present ~ buds * cultivar, family = binomial, data = roses)
print(predict(both, data.frame(buds = 8, cultivar = c("harmonie", "mozart")), type = "response"))
write.csv(rbind(of_model("beaks", beaks), of_model("diabetes", sugar), of_model("aphids", both), of_model("aphids, crossed", crossed)), "coefficients.csv", row.names = FALSE)
write.csv(rbind(whole("beaks", beaks), whole("diabetes", sugar), whole("aphids", both), whole("aphids, crossed", crossed)), "models.csv", row.names = FALSE)

# Are these the numbers of the course?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
