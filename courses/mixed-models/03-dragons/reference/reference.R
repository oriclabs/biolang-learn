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

# Which fields and varieties were there?
fields <- read.csv("data/irrigation.csv")
harvest <- lmer(yield ~ irrigation * variety + (1 | field), fields)
print(summary(harvest), correlation = FALSE)
draw(ggplot(fields, aes(irrigation, yield, colour = variety)) + geom_point(aes(shape = "observed"), size = 2.5) + geom_point(aes(y = fitted(harvest), shape = "expected"), size = 2.5) + labs(shape = "which"), "harvest.svg")

# Do dragons with long wings know more?
dragons <- read.csv("data/dragons.csv")
plain <- ggplot(dragons, aes(wingspan, intelligence, colour = scales))
draw(plain + geom_point(), "dragons.svg")
mountains <- plain + geom_point(size = 1) + facet_wrap(~mountain, ncol = 5)
draw(mountains, "mountains.svg", 7.6, 2.6)

# Which effects are fixed, and which are random?
# lme4's usual optimiser stops a little early here; bobyqa goes on.
patient <- lmerControl(optimizer = "bobyqa")
model <- lmer(intelligence ~ wingspan * scales + (1 + wingspan | mountain), dragons, control = patient)
print(summary(model))
print(ranef(model))

# What do its lines look like?
draw(mountains + geom_line(aes(y = fitted(model))), "lines.svg", 7.6, 2.6)

# May everything be random?
much <- lmer(intelligence ~ wingspan * scales + (1 + wingspan * scales | mountain), dragons, control = patient)
print(summary(much))

# What if the group is only there to be counted?
solutions <- read.csv("data/solutions.csv")
taken_up <- lmer(dissolve ~ solute + (1 | solvent), solutions)
print(summary(taken_up))
draw(ggplot(solutions, aes(solvent, dissolve, colour = solute)) + geom_point(position = position_jitter(0.1, 0, seed = 1)) + geom_line(aes(y = fitted(taken_up), group = solute)), "solutions.svg")
write.csv(fixed_of("everything", much), "everything_fixed.csv", row.names = FALSE)
write.csv(spread_of("everything", much), "everything_spread.csv", row.names = FALSE)
write.csv(rbind(fixed_of("fields", harvest), fixed_of("dragons", model), fixed_of("solutions", taken_up)), "fixed.csv", row.names = FALSE)
write.csv(rbind(spread_of("fields", harvest), spread_of("dragons", model), spread_of("solutions", taken_up)), "spread.csv", row.names = FALSE)
write.csv(rbind(fit_row("fields", harvest), fit_row("dragons", model), fit_row("solutions", taken_up)), "fits.csv", row.names = FALSE)

# Why do some digits differ from the course?
usual <- update(model, control = lmerControl())
print(c(usual = REMLcrit(usual), patient = REMLcrit(model)), digits = 10)
print(VarCorr(usual), comp = "Variance")

# Are these the numbers of the course?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
