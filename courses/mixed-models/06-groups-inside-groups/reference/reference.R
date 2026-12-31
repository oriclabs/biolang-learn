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
  v$grp <- sub("^slice:cat$", "cat:slice", v$grp)
  data.frame(term = paste0(what, ": ", v$grp, ifelse(is.na(v$var1) | v$var1 == "(Intercept)", "", paste0("/", v$var1))), variance = v$vcov, sd = v$sdcor)
}
fit_row <- function(what, m) data.frame(model = what, n = nobs(m), criterion = REMLcrit(m))
# The likelihood ratio test of a model against a smaller one, both fitted by maximum likelihood.
compare <- function(what, large, small) {
  a <- logLik(large)
  b <- logLik(small)
  chi2 <- max(0, 2 * (as.numeric(a) - as.numeric(b)))
  df <- attr(a, "df") - attr(b, "df")
  data.frame(test = what, chi2 = chi2, df = df, p = pchisq(chi2, df, lower.tail = FALSE))
}
sizes <- function(what, m) data.frame(group = paste0(what, ": ", sub("^slice:cat$", "cat:slice", names(ngrps(m)))), levels = unname(ngrps(m)))
patient <- lmerControl(optimizer = "bobyqa")

# Which groups sit inside which?
health <- read.csv("data/health.csv")
inside <- function(rows, a, b) max(tapply(rows[[b]], rows[[a]], function(v) length(unique(v))))
print(c(inside(health, "doctor", "hospital"), inside(health, "hospital", "doctor"), inside(health, "doctor", "treatment")))
draw(ggplot(health, aes(doctor, outcome, colour = treatment)) + geom_point(size = 1) + facet_wrap(~hospital, ncol = 5, scales = "free_x"), "health.svg", 7.6, 2.8)

# How is a model with three levels written?
health_model <- lmer(outcome ~ treatment + (1 | doctor) + (1 | hospital), health, control = patient)
print(summary(health_model))

# Where may a slope differ?
slopes <- lmer(outcome ~ treatment + (1 + treatment | doctor) + (1 + treatment | hospital), health, control = patient)
print(summary(slopes))
specialists <- read.csv("data/health2.csv")
fixed_doctors <- lmer(outcome ~ treatment + (1 | doctor) + (1 + treatment | hospital), specialists, control = patient)
print(summary(fixed_doctors))

# What if names repeat?
paste_rows <- read.csv("data/Pastes.csv")
wrong <- lmer(strength ~ 1 + (1 | batch) + (1 | cask), paste_rows)
paste_rows$unique_cask <- paste(paste_rows$batch, paste_rows$cask, sep = "_")
right <- lmer(strength ~ 1 + (1 | batch) + (1 | unique_cask), paste_rows)
explicit <- lmer(strength ~ 1 + (1 | batch) + (1 | batch:cask), paste_rows)
shorthand <- lmer(strength ~ 1 + (1 | batch/cask), paste_rows)
print(summary(wrong))
print(summary(right))
print(c(REMLcrit(right), REMLcrit(explicit), REMLcrit(shorthand)))
draw(ggplot(paste_rows, aes(unique_cask, strength, colour = batch)) + geom_point() + theme(axis.text.x = element_text(angle = 90, vjust = 0.5)), "pastes.svg", 6.4)

# Does the recipe of a cake matter?
cake <- read.csv("data/cake.csv")
cake <- transform(cake, batch = factor(paste0(recipe, replicate)), temperature = factor(temperature, ordered = TRUE))
ml <- function(formula) lmer(formula, cake, REML = FALSE)
whole <- ml(angle ~ recipe * temperature + (1 | batch))
tests <- rbind(
  compare("cake: without batches", whole, lm(angle ~ recipe * temperature, cake)), compare("cake: without interaction", whole, ml(angle ~ recipe + temperature + (1 | batch))),
  compare("cake: without temperature", whole, ml(angle ~ recipe + (1 | batch))), compare("cake: without recipe", whole, ml(angle ~ temperature + (1 | batch)))
)
print(tests)
print(c(R_holds = AIC(whole)), digits = 10)
heat <- lmer(angle ~ temperature + (1 | batch), cake)
draw(ggplot(cake, aes(temperature, angle)) + geom_point(alpha = 0.7) + geom_line(aes(y = fitted(heat), group = batch), alpha = 0.5), "cake.svg")
baked <- lmer(angle ~ recipe * temperature + (1 | batch), cake)
cake_fixed <- fixed_of("cake", baked)
for (k in 1:5) cake_fixed$term <- sub(c("temperature.L", "temperature.Q", "temperature.C", "temperature^4", "temperature^5")[k], paste0("t", k), cake_fixed$term, fixed = TRUE)
print(cake_fixed)

# How long are the fibres?
fibres <- transform(read.csv("data/parallel.csv"), cat = factor(paste("cat", cat)), slice = factor(slice))
plain <- lmer(length ~ depth + (1 | slice:cat) + (1 | cat), fibres, control = patient)
tilted <- lmer(length ~ depth + (1 | slice:cat) + (1 + depth | cat), fibres, control = patient)
print(summary(plain))
print(summary(tilted))
lines_of <- function(m) geom_abline(aes(intercept = height, slope = tilt, colour = cat), transform(setNames(coef(m)$cat, c("height", "tilt")), cat = rownames(coef(m)$cat)))
draw(ggplot(fibres, aes(depth, length, colour = cat)) + geom_point(alpha = 0.6) + lines_of(plain), "fibres.svg")
own <- transform(setNames(coef(tilted)$cat, c("height", "tilt")), cat = rownames(coef(tilted)$cat))
draw(ggplot(fibres, aes(depth, length, colour = slice)) + geom_point(size = 1) + geom_abline(aes(intercept = height, slope = tilt), own) + facet_wrap(~cat, ncol = 3), "slopes.svg", 6.4, 4)
write.csv(rbind(fixed_of("health", health_model), fixed_of("paste, wrong", wrong), fixed_of("paste", right), cake_fixed, fixed_of("fibres", plain)), "fixed.csv", row.names = FALSE)
write.csv(rbind(spread_of("health", health_model), spread_of("paste, wrong", wrong), spread_of("paste", right), spread_of("cake", baked), spread_of("fibres", plain)), "spread.csv", row.names = FALSE)
write.csv(rbind(fixed_of("slopes", slopes), fixed_of("specialists", fixed_doctors), fixed_of("fibres, slopes", tilted)), "slopes_fixed.csv", row.names = FALSE)
write.csv(rbind(spread_of("slopes", slopes), spread_of("specialists", fixed_doctors), spread_of("fibres, slopes", tilted)), "slopes_spread.csv", row.names = FALSE)
write.csv(rbind(sizes("health", health_model), sizes("paste, wrong", wrong), sizes("paste", right), sizes("cake", baked), sizes("fibres", plain)), "groups.csv", row.names = FALSE)
write.csv(tests, "tests.csv", row.names = FALSE)

# Why do some digits differ from the course?
print(c(usual = REMLcrit(update(slopes, control = lmerControl())), patient = REMLcrit(slopes)), digits = 11)

# Are these the numbers of the course?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
