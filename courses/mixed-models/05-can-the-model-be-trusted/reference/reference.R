# The lesson in R, written by us: the lme4 package, as in the course, and plots of ggplot2.
# Run from the lesson's folder, with data/ beside it.
library(lme4)
library(ggplot2)
library(patchwork)
draw <- function(plot, file, width = 4.8, height = 3.4) {
  svg(file, width = width, height = height)
  print(plot)
  invisible(dev.off())
}

# The pictures that tell whether a mixed model may be trusted.
qq_panel <- function(values, title) ggplot(data.frame(y = values), aes(sample = y)) + geom_qq_line(colour = "#2a78d6") + geom_qq() + labs(title = title, x = "normal quantiles", y = "ours")
diagnose <- function(m, file) {
  d <- data.frame(fitted = fitted(m), residual = resid(m), scaled = resid(m) / sigma(m))
  d$root <- sqrt(abs(d$scaled))
  trend <- function(y) geom_line(data = setNames(as.data.frame(lowess(d$fitted, y)), c("fitted", "y")), aes(fitted, y), colour = "#2a78d6")
  a <- ggplot(d, aes(fitted, residual)) + geom_point() + geom_hline(yintercept = 0, linetype = "dashed") + trend(d$residual) + labs(title = "Is a line right?")
  b <- ggplot(d, aes(fitted, root)) + geom_point() + trend(d$root) + labs(title = "Is the scatter even?", y = "root of |scaled residual|")
  draw(a + b + qq_panel(d$scaled, "Normal residuals?"), file, 7.8, 2.8)
  d$scaled
}
five <- function(what, s) data.frame(model = what, min = min(s), q1 = quantile(s, 0.25, names = FALSE), median = median(s), q3 = quantile(s, 0.75, names = FALSE), max = max(s))
shape <- function(what, v) data.frame(what = what, W = unname(shapiro.test(v)$statistic), p = shapiro.test(v)$p.value)
patient <- lmerControl(optimizer = "bobyqa")
# For the dragons bobyqa stops at a worse fit; this one does not.
simplex <- lmerControl(optimizer = "Nelder_Mead")

# Do the residuals look like noise?
sleep <- transform(read.csv("data/sleepstudy.csv"), Subject = factor(Subject))
model <- lmer(Reaction ~ Days + (1 + Days | Subject), sleep, control = patient)
scaled <- diagnose(model, "sleep.svg")
print(sleep[abs(scaled) > 3, ])

# Are the people normal, too?
persons <- ranef(model)$Subject
draw(qq_panel(persons[, 1], "Heights of the persons") + qq_panel(persons[, 2], "Slopes of the persons"), "persons.svg", 5.6, 2.8)
shapes <- rbind(shape("sleep: residuals", scaled), shape("sleep: heights of the persons", persons[, 1]), shape("sleep: slopes of the persons", persons[, 2]))
print(shapes)

# Could the model have made this data?
made <- stack(simulate(model, 30, seed = 3))
draw(ggplot(made, aes(values, group = ind)) + geom_density(colour = "#9ec5f4", linewidth = 0.4) + geom_density(aes(Reaction, group = NULL), sleep, colour = "#0b6b3a", linewidth = 1) + labs(x = "Reaction"), "imitations.svg")

# Does one person decide the result?
left_out <- do.call(rbind, lapply(levels(sleep$Subject), function(p) {
  m <- lmer(Reaction ~ Days + (1 + Days | Subject), droplevels(sleep[sleep$Subject != p, ]), control = patient)
  data.frame(person = p, slope = fixef(m)[2], error = coef(summary(m))[2, 2], sd = sigma(m))
}))
print(left_out)
draw(ggplot(left_out, aes(person, slope)) + geom_hline(yintercept = fixef(model)[2], colour = "#2a78d6") + geom_point(size = 2.5) + labs(x = "without this person", y = "ms a day"), "left-out.svg", 6.4)

# How do the dragons do?
dragons <- read.csv("data/dragons.csv")
of_dragons <- diagnose(lmer(intelligence ~ wingspan + scales + (1 + wingspan | mountain), dragons, control = simplex), "dragons.svg")

# What does a bad fit look like?
plants <- transform(read.csv("data/Arabidopsis.csv"), fruits = total.fruits, gen = factor(gen), rack = factor(rack), nutrient = factor(nutrient))
crowded <- lmer(fruits ~ nutrient + rack + status + amd + reg + (1 | popu) + (1 | gen), plants, control = patient)
of_plants <- diagnose(crowded, "plants.svg")
shapes <- rbind(shapes, shape("dragons: residuals", of_dragons), shape("plants: residuals", of_plants))
other <- function(formula) { m <- lmer(formula, sleep); resid(m) / sigma(m) }
fives <- rbind(five("sleep: heights and slopes", scaled), five("sleep: heights", other(Reaction ~ Days + (1 | Subject))), five("sleep: slopes", other(Reaction ~ Days + (0 + Days | Subject))), five("dragons", of_dragons), five("plants", of_plants))
print(fives)
write.csv(shapes, "shapes.csv", row.names = FALSE)
write.csv(fives, "residuals.csv", row.names = FALSE)
write.csv(left_out, "left_out.csv", row.names = FALSE)
write.csv(data.frame(what = c("plants without fruit", "plants expected to have less than none"), value = c(sum(plants$fruits == 0), sum(fitted(crowded) < 0))), "summary.csv", row.names = FALSE)

# Are these the numbers of the course?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
