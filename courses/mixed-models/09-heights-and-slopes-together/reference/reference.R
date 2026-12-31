# The lesson in R, written by us: the lme4 package, as in the course, and plots of ggplot2.
# Run from the lesson's folder, with data/ beside it.
library(lme4)
library(ggplot2)

draw <- function(plot, file, width = 4.8, height = 3.4) {
  svg(file, width = width, height = height)
  print(plot)
  invisible(dev.off())
}
# What a fitted model says, as rows: its fixed effects, how much the groups differ, and how well it fits.
fixed_of <- function(what, m) {
  s <- coef(summary(m))
  data.frame(term = paste0(what, ": ", rownames(s)), estimate = s[, "Estimate"], error = s[, "Std. Error"], t = s[, "t value"])
}
spread_of <- function(what, m) {
  v <- as.data.frame(VarCorr(m))
  v <- v[is.na(v$var2), ]
  v$grp <- sub("subject.1", "subject", v$grp, fixed = TRUE)
  data.frame(term = paste0(what, ": ", v$grp, ifelse(is.na(v$var1) | v$var1 == "(Intercept)", "", paste0("/", v$var1))), variance = v$vcov, sd = v$sdcor)
}
fit_row <- function(what, m) data.frame(model = what, n = nobs(m), criterion = REMLcrit(m))

# Who gets better at planking?
planks <- transform(read.csv("data/planking.csv"), subject = factor(subject))
draw(ggplot(planks, aes(week, plank_time, group = subject)) + geom_line(alpha = 0.4) + labs(y = "seconds"), "planks.svg")
patient <- lmerControl(optimizer = "bobyqa")
model <- lmer(plank_time ~ week + (1 + week | subject), planks, control = patient)
print(summary(model))

# What would we expect if heights and slopes were independent?
v <- as.data.frame(VarCorr(model))
sds <- v$sdcor[1:2]
r <- v$sdcor[3]
ellipse <- function(r) {
  angle <- 2 * pi * (0:100) / 100
  k <- sqrt(-2 * log(0.1))
  data.frame(height = k * sds[1] * cos(angle), slope = k * sds[2] * (r * cos(angle) + sqrt(1 - r^2) * sin(angle)))
}
cloud <- function(points, r, file) draw(ggplot(points, aes(height, slope)) + geom_path(data = ellipse(r), colour = "#888888") + geom_point() + labs(x = "height, seconds from the average", y = "slope, seconds a week"), file)
set.seed(13)
cloud(data.frame(height = rnorm(45, 0, sds[1]), slope = rnorm(45, 0, sds[2])), 0, "independent.svg")

# What do we see?
persons <- setNames(ranef(model)$subject, c("height", "slope"))
cloud(persons, r, "together.svg")
print(c(r, cor(persons$height, persons$slope)))

# What are the three numbers for?
week <- 0:10
apart <- data.frame(week = week, sd = sqrt(v$vcov[1] + 2 * week * v$vcov[3] + week^2 * v$vcov[2]))
print(apart)
draw(ggplot(apart, aes(week, sd)) + geom_line() + geom_point() + labs(y = "how much persons differ (seconds)"), "apart.svg")

# May the correlation be left out?
apart_model <- lmer(plank_time ~ week + (1 + week || subject), planks, control = patient)
print(summary(apart_model))
loose <- ranef(apart_model)$subject
print(anova(apart_model, model, refit = FALSE))
write.csv(rbind(fixed_of("together", model), fixed_of("independent", apart_model)), "fixed.csv", row.names = FALSE)
write.csv(rbind(spread_of("together", model), spread_of("independent", apart_model)), "spread.csv", row.names = FALSE)
write.csv(data.frame(
  what = c("correlation in the model", "of the 45 persons", "of the 45 persons, left out of the model", "criterion, together", "criterion, independent"),
  value = c(r, cor(persons$height, persons$slope), cor(loose[, 1], loose[, 2]), REMLcrit(model), REMLcrit(apart_model))
), "summary.csv", row.names = FALSE)
write.csv(apart, "apart.csv", row.names = FALSE)

# Why do some digits differ from the course?
usual <- lmer(plank_time ~ week + (1 + week || subject), planks)
print(c(usual = REMLcrit(usual), patient = REMLcrit(apart_model)), digits = 11)

# Are these the numbers of the course?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
