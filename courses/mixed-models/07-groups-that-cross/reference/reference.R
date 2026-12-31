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
# The likelihood ratio test of a model against a smaller one, both fitted by maximum likelihood.
compare <- function(what, large, small) {
  a <- logLik(large)
  b <- logLik(small)
  chi2 <- max(0, 2 * (as.numeric(a) - as.numeric(b)))
  df <- attr(a, "df") - attr(b, "df")
  data.frame(test = what, chi2 = chi2, df = df, p = pchisq(chi2, df, lower.tail = FALSE))
}
patient <- lmerControl(optimizer = "bobyqa")

# Nested or crossed?
words <- transform(read.csv("data/stroop.csv"), item = factor(item))
print(range(tapply(words$subject, words$item, function(s) length(unique(s)))))
draw(ggplot(words, aes(subject, reaction_time, colour = congruency)) + geom_boxplot() + labs(y = "reaction time (ms)"), "stroop.svg")

# How are crossed groups written?
stroop <- lmer(reaction_time ~ congruency + (1 | item) + (1 + congruency | subject), words, control = patient)
print(summary(stroop))

# What if not every pair was measured?
worn <- transform(read.csv("data/abrasion.csv"), run = factor(paste("run", run)), position = factor(paste0("p", position)))
draw(ggplot(worn, aes(position, run, fill = wear)) + geom_tile() + geom_text(aes(label = material), size = 5), "square.svg", 4.2)
wear <- lmer(wear ~ material + (1 | run) + (1 | position), worn, control = patient)
print(summary(wear))
print(coef(summary(lm(wear ~ material, worn))))

# What if there is no question but the scatter?
plates <- read.csv("data/Penicillin.csv")
halo <- lmer(diameter ~ (1 | sample) + (1 | plate), plates, control = patient)
print(summary(halo))
draw(ggplot(plates, aes(plate, diameter, colour = sample)) + geom_jitter(width = 0.2, height = 0) + geom_line(aes(y = fitted(halo), group = sample)), "penicillin.svg", 6.4)

# Do people speak higher when they are polite?
voices <- na.omit(read.csv("data/politeness.csv"))
voices <- transform(voices, context = factor(context), gender = factor(gender))
finer <- lmerControl(optCtrl = list(xtol_abs = 1e-12, ftol_abs = 1e-12, maxeval = 1e5))
all_random <- lmer(pitch ~ gender * context + (1 + gender * context | sentence) + (1 + context | subject), voices, control = finer)
again <- getME(all_random, "theta")
all_random <- lmer(pitch ~ gender * context + (1 + gender * context | sentence) + (1 + context | subject), voices, control = finer, start = again)
print(summary(all_random))
pitch <- lmer(pitch ~ gender * context + (1 | sentence) + (1 | subject), voices, control = patient)
print(summary(pitch))
ml <- function(formula) lmer(formula, voices, REML = FALSE, control = patient)
small <- ml(pitch ~ gender * context + (1 | sentence) + (1 | subject))
added <- ml(pitch ~ gender + context + (1 | sentence) + (1 | subject))
tests <- rbind(
  compare("pitch: everything random or heights only", ml(pitch ~ gender * context + (1 + gender * context | sentence) + (1 + context | subject)), small),
  compare("pitch: interaction", small, added), compare("pitch: context", added, ml(pitch ~ gender + (1 | sentence) + (1 | subject)))
)
print(tests)
voices$fitted_pitch <- fitted(pitch)
voices$who <- paste(voices$gender, voices$context)
draw(ggplot(voices, aes(who, pitch, colour = gender)) + geom_point(alpha = 0.7) + geom_line(aes(y = fitted_pitch, group = paste(sentence, subject)), alpha = 0.5) + stat_summary(fun = mean, geom = "point", size = 4) + labs(x = NULL), "pitch.svg")
write.csv(rbind(fixed_of("wear", wear), fixed_of("penicillin", halo), fixed_of("pitch", pitch)), "fixed.csv", row.names = FALSE)
write.csv(rbind(spread_of("wear", wear), spread_of("penicillin", halo), spread_of("pitch", pitch)), "spread.csv", row.names = FALSE)
write.csv(rbind(fixed_of("stroop", stroop), fixed_of("everything", all_random)), "slopes_fixed.csv", row.names = FALSE)
write.csv(rbind(spread_of("stroop", stroop), spread_of("everything", all_random)), "slopes_spread.csv", row.names = FALSE)
write.csv(tests[1, ], "slopes_tests.csv", row.names = FALSE)
write.csv(tests[-1, ], "tests.csv", row.names = FALSE)

# Why do some digits differ from the course?
usual <- lmer(pitch ~ gender * context + (1 + gender * context | sentence) + (1 + context | subject), voices)
print(c(usual = REMLcrit(usual), patient = REMLcrit(all_random)), digits = 11)

# Are these the numbers of the course?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
