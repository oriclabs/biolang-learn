# The lesson in base R: the intervals and tests of the book's eighth chapter with R's own functions,
# its plots, and the tables the other programs write. The code is ours. Run from the lesson's
# folder, with data/ beside it.
blue <- "#569BBD"; red <- "#F05133"; green <- "#4C721D"; pale <- "#C6DEE9"
draw <- function(file, plot, width = 5.6, height = 3.2, margins = c(4.5, 4.5, 1, 1)) {
  svg(file, width = width, height = height)
  par(mar = margins)
  force(plot)
  invisible(dev.off())
}
columns <- function(x, y, marked, labels, file) draw(file, barplot(y, names.arg = x, col = ifelse(marked, red, pale), xlab = labels[1], ylab = labels[2]))
say <- function(...) cat(sprintf(...), sep = "")
percent <- function(p) sprintf("%.1f%%", 100 * p)

# Estimate one proportion.
# The interval of an estimate that is nearly normal: estimate ± z × standard error.
interval <- function(what, estimate, std_error, level = 0.95) {
  margin <- qnorm(1 - (1 - level) / 2) * std_error
  data.frame(what, estimate, std_error, level, lower = estimate - margin, upper = estimate + margin)
}
share <- function(p, n) sqrt(p * (1 - p) / n)
tell <- function(i) say("%s: %.4f, %.0f%% interval %.4f to %.4f\n", i$what, i$estimate, 100 * i$level, i$lower, i$upper)
melanoma <- interval("melanoma, response", 21 / 52, share(21 / 52, 52))
ebola <- interval("quarantine after Ebola", 0.82, share(0.82, 1042))
tell(rbind(melanoma, ebola))
# prop.test() gives Wilson's interval, which is better for small samples. This is the simple one again.
say("proportion_test: %.4f to %.4f\n", melanoma$lower, melanoma$upper)

# Test one proportion.
# The z-test: how many standard errors an estimate is from the value under the null hypothesis.
z_test <- function(what, distance, std_error, alternative = "two.sided") {
  z <- distance / std_error
  data.frame(what, distance, std_error, z, p = if (alternative == "greater") pnorm(-z) else 2 * pnorm(-abs(z)))
}
tell_z <- function(t) say("%s: z = %.3f, p = %.4f\n", t$what, t$z, t$p)
surgery <- z_test("lung cancer surgery against 0.60", 80 / 120 - 0.6, share(0.6, 120))
response <- z_test("melanoma, more than 0.30", 21 / 52 - 0.3, share(0.3, 52), "greater")
active <- z_test("active adults, more than 0.50", 76 / 135 - 0.5, share(0.5, 135), "greater")
tell_z(rbind(surgery, response, active))
stopifnot(all.equal(surgery$p, prop.test(80, 120, 0.6, correct = FALSE)$p.value))
say("expected under the null: %.0f and %.0f patients; two-sided for melanoma p = %.4f\n", 120 * 0.6, 120 * 0.4, 2 * response$p)

# Use exact probabilities when counts are small.
exact <- function(what, p) data.frame(what, p)
tell_p <- function(e) say("%s: p = %.4e\n", e$what, e$p)
avastin <- exact("Avastin against 0.05, twice the upper tail", 2 * binom.test(24, 85, 0.05, "greater")$p.value)
liver <- exact("liver donors, less than 0.10", binom.test(3, 62, 0.1, "less")$p.value)
tell_p(rbind(avastin, liver))
say("expected responses %.2f, expected complications %.1f; 0 to 3 complications by hand: %.4f\n", 85 * 0.05, 62 * 0.1, sum(dbinom(0:3, 62, 0.1)))
columns(0:16, dbinom(0:16, 62, 0.1), 0:16 <= 3, c("Complications in 62 surgeries", "Probability if p = 0.10"), "liver_exact.svg")

# Choose how many to ask.
size <- function(what, p, margin, level = 0.95) {
  needed <- (qnorm(1 - (1 - level) / 2) / margin)^2 * p * (1 - p)
  data.frame(what, p, margin, level, needed, n = ceiling(needed))
}
tell_n <- function(s) say("%s: %.2f, so %d\n", s$what, s$needed, s$n)
organs <- size("organ grafts, within 0.10", 0.5, 0.1)
congress <- size("approval of Congress, within 0.04", 0.19, 0.04)
tell_n(rbind(organs, congress))
say("the quick rule, 1 over the margin squared: %.0f\n", 1 / 0.1^2)

# Compare two proportions.
gap <- function(what, p1, n1, p2, n2, level = 0.95) interval(what, p1 - p2, sqrt(p1 * (1 - p1) / n1 + p2 * (1 - p2) / n2), level)
# Under the null hypothesis both groups share one proportion.
gap_test <- function(what, p1, n1, p2, n2) {
  pooled <- (p1 * n1 + p2 * n2) / (n1 + n2)
  z_test(what, p1 - p2, sqrt(pooled * (1 - pooled) * (1 / n1 + 1 / n2)))
}
wording <- gap("health law, original minus reversed order", 0.47, 771, 0.34, 732, 0.9)
deaths <- gap("breast cancer deaths, mammogram minus control", 500 / 44925, 44925, 505 / 44910, 44910)
deaths_test <- gap_test("breast cancer deaths", 500 / 44925, 44925, 505 / 44910, 44910)
tell(rbind(wording, deaths))
tell_z(deaths_test)
# prop.test() reports z squared.
same_two <- prop.test(c(500, 505), c(44925, 44910), correct = FALSE)
say("proportion_test: z = %.3f, p = %.4f\n", -sqrt(same_two$statistic), same_two$p.value)

# Count what you would expect.
# The chi-square test of a table without a correction, and a row for each cell.
independence <- function(what, rows, names, columns) {
  test <- suppressWarnings(chisq.test(rows, correct = FALSE))
  by_row <- function(m) as.vector(t(m))
  list(row = data.frame(what, statistic = test$statistic, df = test$parameter, p = test$p.value, row.names = NULL),
       cells = data.frame(what = paste0(what, ": ", rep(names, each = length(columns)), ", ", columns), observed = by_row(test$observed), expected = by_row(test$expected), residual = by_row(test$residuals)))
}
tell_table <- function(t) say("%s: chi-square %.4f, df %d, p = %.2e\n", t$row$what, t$row$statistic, t$row$df, t$row$p)
tell_cells <- function(t) with(t$cells, say("    %s: %d seen, %.2f expected, residual %.2f\n", sub(".*: ", "", what), observed, expected, residual))
two_by_two <- function(...) matrix(c(...), ncol = 2, byrow = TRUE)
mammogram <- independence("mammograms", two_by_two(500, 44425, 505, 44405), c("mammogram", "control"), c("died", "alive"))
hiv <- independence("HIV in infants", two_by_two(60, 27, 87, 113), c("virologic failure", "stable disease"), c("nevirapine", "lopinavir"))
for (t in list(mammogram, hiv)) { tell_table(t); tell_cells(t) }

# Turn chi-square into a p-value.
draw("chi_square_curves.svg", {
  plot(NULL, xlim = c(0, 25), ylim = c(0, 0.5), yaxt = "n", xlab = "", ylab = "")
  for (i in 1:3) curve(dchisq(x, c(2, 4, 9)[i]), 0, 25, n = 251, add = TRUE, col = c(blue, red, green)[i], lwd = 2)
  legend("topright", legend = c(2, 4, 9), col = c(blue, red, green), lwd = 2, title = "Degrees of freedom")
}, 6.5, 3.2, c(3, 1, 1, 1))
draw("mammogram_p.svg", {
  x <- seq(mammogram$row$statistic, 5, length.out = 251)
  plot(x, dchisq(x, 1), type = "n", xlim = c(0, 5), ylim = c(0, max(dchisq(x, 1))), yaxt = "n", xlab = "", ylab = "")
  polygon(c(x[1], x, 5), c(0, dchisq(x, 1), 0), col = blue, border = NA)
  lines(x, dchisq(x, 1))
}, 4.4, 2.4, c(3, 1, 1, 1))
say("mammograms: z squared %.4f is chi-square %.4f\n", deaths_test$z^2, mammogram$row$statistic)
upper <- c(0.3, 0.2, 0.1, 0.05, 0.02, 0.01, 0.005, 0.001)
critical <- outer(1:7, upper, function(df, p) qchisq(p, df, lower.tail = FALSE))
colnames(critical) <- c("p300", "p200", "p100", "p050", "p020", "p010", "p005", "p001")
say("cut-offs for p = 0.05: %s\n", paste(sprintf("%.2f", critical[, "p050"]), collapse = ", "))
corrected <- chisq.test(two_by_two(60, 27, 87, 113))
say("HIV with Yates' correction: chi-square %.4f, p = %.2e\n", corrected$statistic, corrected$p.value)

# See which cells stand out.
famuss <- read.csv("data/famuss.csv")
races <- c("African Am", "Asian", "Caucasian", "Hispanic", "Other")
genotypes <- c("CC", "CT", "TT")
by_race <- unclass(table(factor(famuss$race, races), factor(famuss$actn3.r577x, genotypes)))
race <- independence("genotype by race", by_race, races, genotypes)
tell_table(race); tell_cells(race)
draw("race_genotype.svg", {
  par(xpd = NA)
  barplot(t(prop.table(by_race, 1)), col = c(red, pale, blue), ylab = "Share of the group", cex.names = 0.8)
  legend("right", inset = -0.16, legend = genotypes, fill = c(red, pale, blue), title = "Genotype")
}, 6.4, 3.2, c(3, 4.5, 1, 7))
trial <- read.csv("data/LEAP.csv")
leap <- independence("peanuts", unclass(table(trial$treatment.group, trial$overall.V60.outcome)), c("avoided", "eaten"), c("allergic", "not allergic"))
tell_table(leap); tell_cells(leap)
say("peanuts with Yates' correction: chi-square %.2f\n", chisq.test(two_by_two(36, 227, 5, 262))$statistic)

# Add up the tables: Fisher's exact test.
# 17 of 29 patients were cured. How many of them are among the 16 with an infusion?
cured <- 4:16
probability <- dhyper(cured, 16, 13, 17)
as_unlikely <- probability <= dhyper(13, 16, 13, 17) * 1.0000001
say("%d of 17 cured with an infusion: probability %.2e\n", cured[as_unlikely], probability[as_unlikely])
columns(cured, probability, as_unlikely, c("Cured with an infusion, of 17 cured", "Probability if it does not matter"), "infusion_tables.svg")
fisher <- function(what, a, b, c, d, alternative = "two.sided") exact(what, fisher.test(two_by_two(a, b, c, d), alternative = alternative)$p.value)
infusion_one <- fisher("infusion, one-sided", 13, 3, 4, 9, "greater")
infusion_two <- fisher("infusion, two-sided", 13, 3, 4, 9)
tell_p(rbind(infusion_one, infusion_two))
say("cured with an infusion, expected %.2f\n", 16 * 17 / 29)

# Test counts against a model.
fits <- function(what, observed, shares, names) {
  test <- chisq.test(observed, p = shares)
  list(row = data.frame(what, statistic = test$statistic, df = test$parameter, p = test$p.value, row.names = NULL),
       cells = data.frame(what = paste0(what, ": ", names), observed, expected = test$expected, residual = test$residuals))
}
census <- fits("volunteers and census", c(27, 55, 467, 46), c(0.128, 0.01, 0.804, 0.058), c("African American", "Asian", "Caucasian", "other"))
mendel <- fits("Arabidopsis 1:2:1", c(84, 233, 134), c(0.25, 0.5, 0.25), c("AA", "AB", "BB"))
for (t in list(census, mendel)) { tell_table(t); tell_cells(t) }

# Start from the cases.
say("no case among 1000 births: probability %.3f at 1.9 in 1000, %.3f at 3\n", dbinom(0, 1000, 0.0019), dbinom(0, 1000, 0.003))
ssri <- independence("SSRI and newborns", two_by_two(14, 6, 323, 830), c("exposed", "unexposed"), c("ill", "healthy"))
tell_table(ssri); tell_cells(ssri)
ssri_exact <- fisher("SSRI and newborns", 14, 6, 323, 830)
tell_p(ssri_exact)
# Odds ratio and relative risk of exposed with, exposed without, unexposed with, unexposed without.
odds <- function(what, a, b, c, d) data.frame(what = paste("odds ratio:", what), value = a * d / (b * c))
risk <- function(what, a, b, c, d) data.frame(what = paste("relative risk:", what), value = (a / (a + b)) / (c / (c + d)))
tell_m <- function(m) say("%s %.3f\n", m$what, m$value)
measured <- rbind(risk("failure with nevirapine", 60, 87, 27, 113), odds("failure with nevirapine", 60, 87, 27, 113), odds("ill newborn with SSRI", 14, 6, 323, 830))
tell_m(measured)
say("failure: %s with nevirapine, %s with lopinavir, %s more\n", percent(60 / 147), percent(27 / 140), percent(60 / 147 - 27 / 140))

# Practise on one proportion.
polls <- data.frame(what = c("road test at 65", "fireworks", "equality", "legal marijuana", "health plan, independents", "court ruling", "study abroad", "suffering in Greece"),
  label = c("Road test", "Fireworks", "Equality", "Marijuana", "Health plan", "Court", "Abroad", "Greece"),
  p = c(0.66, 0.56, 0.82, 0.61, 0.55, 0.46, 0.55, 0.25), n = c(1018, 600, 1390, 1578, 617, 1012, 1509, 1000), level = c(rep(0.95, 6), 0.9, 0.95))
poll_intervals <- with(polls, interval(what, p, share(p, n), level))
with(poll_intervals, say("%s: %.4f to %.4f, margin %.4f\n", what, lower, upper, upper - estimate))
draw("poll_intervals.svg", {
  plot(1:8, polls$p, type = "n", xlim = c(0.5, 8.5), ylim = c(0.2, 0.85), xaxt = "n", xlab = "", ylab = "Share who say yes")
  axis(1, 1:8, polls$label, cex.axis = 0.7)
  abline(h = 0.5, lty = 2)
  segments(1:8, poll_intervals$lower, 1:8, poll_intervals$upper)
  points(1:8, polls$p, pch = 19, col = blue)
}, 7.2)
one_more <- rbind(interval("students who smoke", 40 / 200, share(0.2, 200)), interval("contraceptive pills", 15 / 100, share(0.15, 100)))
tell(one_more)
one_tests <- rbind(z_test("health plan, more than 0.50", 0.55 - 0.5, share(0.5, 617), "greater"), z_test("12% vegetarians among 125", 0.12 - 0.08, share(0.08, 125)), z_test("12% vegetarians among 250", 0.12 - 0.08, share(0.08, 250)),
  z_test("85% optimists among 60", 0.85 - 0.77, share(0.77, 60)), z_test("85% optimists among 120", 0.85 - 0.77, share(0.77, 120)))
tell_z(one_tests)
pill <- exact("contraceptive pills, more than 0.05", binom.test(6, 50, 0.05, "greater")$p.value)
tell_p(pill)
sizes <- rbind(size("legal marijuana, within 0.02", 0.61, 0.02), size("health plan, within 0.01 at 90%", 0.55, 0.01, 0.9), size("liver damage, within 0.02 at 98%", 0.5, 0.02, 0.98), size("students who smoke, within 0.02", 0.2, 0.02))
tell_n(sizes)
say("liver damage at 20 dollars each: %d dollars\n", 20 * sizes$n[3])

# Practise on two proportions.
gaps <- rbind(gap("health plan, Democrats minus independents", 0.79, 347, 0.55, 617), gap("too little sleep, California minus Oregon", 0.08, 11545, 0.088, 4691), gap("remdesivir minus placebo", 103 / 158, 158, 45 / 78, 78))
tell(gaps)
gap_tests <- rbind(gap_test("too little sleep, California and Oregon", 0.08, 11545, 0.088, 4691), gap_test("remdesivir and placebo", 103 / 158, 158, 45 / 78, 78), gap_test("no vitamins, autism and typical", 111 / 254, 254, 70 / 229, 229),
  gap_test("short sleep, truck drivers and others", 35 / 203, 203, 35 / 292, 292), gap_test("diabetes, employed and unemployed", 0.015, 47774, 0.025, 5855))
tell_z(gap_tests)
say("smallest expected count: bruised woman %.1f, heart transplants %.1f\n", 20 * 20 / 45, 34 * 28 / 103)

# Practise on tables.
support <- independence("quitting with a support group", two_by_two(40, 110, 30, 120), c("patch and support", "patch only"), c("quit", "still smoke"))
worm <- independence("parasitic worm", two_by_two(52, 2, 31, 24, 42, 14), c("three drugs", "two drugs", "two drugs yearly"), c("clear", "not clear"))
prevend <- read.csv("data/prevend.samp.csv")
schools <- independence("statins by education", unclass(table(prevend$Statin, prevend$Education)), c("nonuser", "user"), c("primary", "lower secondary", "upper secondary", "university"))
coffee <- independence("coffee and depression", rbind(c(670, 373, 905, 564, 95), c(11545, 6244, 16329, 11726, 2288)), c("depression", "none"), c("1 cup a week or less", "2 to 6 a week", "1 a day", "2 to 3 a day", "4 or more a day"))
nets <- independence("mosquito nets", two_by_two(22, 78, 30, 70), c("net", "no net"), c("malaria", "none"))
fraud <- independence("claims by size", rbind(c(10, 17, 4), c(90, 33, 16)), c("not allowed", "allowed"), c("small", "medium", "large"))
tables <- list(support, worm, schools, coffee, nets, fraud)
for (t in tables) tell_table(t)
for (t in list(support, schools, fraud)) tell_cells(t)
say("depression, 2 to 6 cups a week: %.2f expected, adds %.2f; depressed overall %s\n", coffee$cells$expected[2], coffee$cells$residual[2]^2, percent(2607 / 50739))
malaria <- risk("malaria without a net", 30, 70, 22, 78)
tell_m(malaria)

# Practise on small counts, models and cases.
small <- rbind(fisher("tuberculosis treatment stopped, diabetes", 0, 54, 54, 1126), fisher("anxiety and company", 12, 5, 4, 9), fisher("salt and cardiovascular death", 5, 30, 2, 23), fisher("weight-loss drug and disorder", 10, 2000, 7, 4000))
tell_p(small)
say("anxiety: this table %.4f; salt: %s for 5, 6 and 7 with much salt\n", dhyper(12, 17, 13, 16), paste(sprintf("%.4f", dhyper(5:7, 7, 53, 35)), collapse = ", "))
models <- list(fits("textbook", c(71, 30, 25), c(0.6, 0.25, 0.15), c("bought", "printed", "online")), fits("barking deer", c(4, 16, 61, 345), c(0.048, 0.147, 0.396, 0.409), c("woods", "grass", "deciduous forest", "other")))
for (t in models) { tell_table(t); tell_cells(t) }
retrospective <- list(independence("early diabetes", two_by_two(15, 25, 5, 55), c("50 or younger", "older"), c("cardiovascular disease", "none")), independence("farm children", two_by_two(19, 939, 11566, 263757), c("farm", "no farm"), c("asthma", "none")),
  independence("green tea", two_by_two(17, 30, 283, 541), c("tea", "no tea"), c("carcinoma", "none")))
for (t in retrospective) tell_table(t)
more <- rbind(odds("cardiovascular disease with later diabetes", 5, 55, 15, 25), odds("survival with blood thinner", 14, 26, 11, 39), risk("survival with blood thinner", 14, 26, 11, 39), odds("disorder with weight-loss drug", 10, 7, 2000, 4000),
  odds("asthma on a farm", 19, 939, 11566, 263757), risk("asthma on a farm", 19, 939, 11566, 263757), odds("carcinoma with green tea", 17, 30, 283, 541))
tell_m(more)

every_table <- c(list(mammogram, hiv, race, leap, census, mendel, ssri), tables, models, retrospective)
save <- function(rows, file) write.csv(rows, file, row.names = FALSE)
save(rbind(melanoma, ebola, wording, deaths, poll_intervals, one_more, gaps), "intervals.csv")
save(rbind(surgery, response, active, deaths_test, one_tests, gap_tests), "z_tests.csv")
save(rbind(avastin, liver, infusion_one, infusion_two, ssri_exact, pill, small), "exact.csv")
save(rbind(organs, congress, sizes), "sizes.csv")
save(do.call(rbind, lapply(every_table, function(t) t$row)), "chi_square.csv")
save(do.call(rbind, lapply(every_table, function(t) t$cells)), "cells.csv")
save(rbind(measured, malaria, more), "measures.csv")
save(data.frame(what = paste(1:7, "df"), critical), "critical_values.csv")
