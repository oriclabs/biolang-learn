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
  data.frame(term = paste0(what, ": ", v$grp, ifelse(is.na(v$var1) | v$var1 == "(Intercept)", "", paste0("/", v$var1))), variance = v$vcov, sd = v$sdcor)
}
fit_row <- function(what, m) data.frame(model = what, n = nobs(m), criterion = REMLcrit(m))

# What do the measurements look like?
sleep <- transform(read.csv("data/sleepstudy.csv"), Subject = factor(Subject))
overall <- lm(Reaction ~ Days, sleep)
line <- geom_abline(intercept = coef(overall)[1], slope = coef(overall)[2])
draw(ggplot(sleep, aes(Days, Reaction)) + geom_point() + geom_abline(intercept = coef(overall)[1], slope = coef(overall)[2], colour = "#2a78d6"), "sleep.svg")
print(coef(summary(overall)))

# What if every person has a height of their own?
heights <- lmer(Reaction ~ Days + (1 | Subject), sleep)
print(summary(heights))
panels <- ggplot(sleep, aes(Days, Reaction)) + geom_point(size = 1) + line + facet_wrap(~Subject, ncol = 6)
blue <- geom_line(aes(y = fitted(heights)), colour = "#2a78d6")
draw(panels + blue, "heights.svg", 7.6, 4.6)

# What if every person has a slope of their own, too?
slopes <- lmer(Reaction ~ Days + (1 + Days | Subject), sleep)
print(summary(slopes))
draw(panels + blue + geom_line(aes(y = fitted(slopes)), colour = "#d03b3b"), "slopes.svg", 7.6, 4.6)
draw(ggplot(sleep, aes(Days, Reaction)) + geom_point() + geom_line(aes(y = fitted(slopes), group = Subject), colour = "#d03b3b") + geom_line(aes(y = fitted(overall)), linewidth = 1), "together.svg")

# And slopes without heights?
only <- lmer(Reaction ~ Days + (0 + Days | Subject), sleep)
print(summary(only))
draw(ggplot(sleep, aes(Days, Reaction)) + geom_point() + geom_line(aes(y = fitted(only), group = Subject), colour = "#4a3aa7"), "only.svg")

# What is shrinkage?
own <- t(sapply(split(sleep, sleep$Subject), function(d) coef(lm(Reaction ~ Days, d))))
mixed <- coef(slopes)$Subject
persons <- data.frame(person = rownames(own), own_height = own[, 1], own_slope = own[, 2], height = mixed[, 1], slope = mixed[, 2])
print(persons)
draw(ggplot(persons, aes(own_slope, own_height)) + geom_segment(aes(xend = slope, yend = height), colour = "#888888") + geom_point(colour = "#1baf7a", size = 2.2) + geom_point(aes(slope, height), colour = "#d03b3b", size = 2.2) + labs(x = "slope", y = "height on day 0"), "shrinkage.svg")
write.csv(rbind(fixed_of("heights", heights), fixed_of("both", slopes), fixed_of("slopes only", only)), "fixed.csv", row.names = FALSE)
write.csv(rbind(spread_of("heights", heights), spread_of("both", slopes), spread_of("slopes only", only)), "spread.csv", row.names = FALSE)
write.csv(rbind(fit_row("heights", heights), fit_row("both", slopes), fit_row("slopes only", only)), "fits.csv", row.names = FALSE)
write.csv(persons, "persons.csv", row.names = FALSE)

# Are these the numbers of the course?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
