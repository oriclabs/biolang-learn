# The lesson in base R: t-tests, power and ANOVA of the book's fifth chapter, with the tables the
# other programs write. The code is ours. Run from the lesson's folder, with data/ beside it.
blue <- "#569BBD"; red <- "#F05133"; pale <- "#C6DEE9"
draw <- function(file, plot, width = 6, height = 3.4, margins = c(4.5, 4.5, 1, 1), ...) {
  svg(file, width = width, height = height)
  par(mar = margins, ...)
  force(plot)
  invisible(dev.off())
}
boxes <- function(rows, x, levels, y, label, file, width) draw(file, boxplot(rows[[y]] ~ factor(rows[[x]], levels), xlab = "", ylab = label, col = pale), width)
# One histogram for each list(title, values, lowest edge, width of a bin, number of bins), side by side or in rows.
hists <- function(panels, columns, label, file, width = 6, height = 3.4, ...) {
  rows <- ceiling(length(panels) / columns)
  draw(file, for (p in panels) hist(p[[2]], breaks = p[[3]] + 0:p[[5]] * p[[4]], main = p[[1]], font.main = 1, cex.main = 1, xlab = label, col = blue, ...),
    width, height, c(4.2, 4.2, 1.8, 1), mfrow = c(rows, columns))
}
# An empty plot for curves, and the area under one between two values.
frame <- function(from, to, top, label = "", ...) {
  plot(NULL, xlim = c(from, to), ylim = c(0, top), yaxt = "n", xlab = label, ylab = "", ...)
}
area <- function(density, low, high, colour = blue) {
  x <- seq(low, high, length.out = 301)
  polygon(c(low, x, high), c(0, density(x), 0), col = colour, border = NA)
}
line <- function(density, low, high, ...) lines(seq(low, high, length.out = 301), density(seq(low, high, length.out = 301)), ...)

# Swap the normal curve for t.
t18 <- function(x) dt(x, 18)
t20 <- function(x) dt(x, 20)
draw("t_and_normal.svg", {
  frame(-4.2, 4.2, 0.4)
  line(dnorm, -4.2, 4.2, lty = 3)
  line(function(x) dt(x, 2), -4.2, 4.2, col = blue)
}, 6, 2.8, c(3, 1, 1, 1))
shades <- c("black", "#1F5C7A", blue, "#94C1D6", "#C6DEE9")
draw("t_degrees.svg", {
  frame(-3.5, 6, 0.4)
  line(dnorm, -3.5, 6)
  for (i in 2:5) line(function(x) dt(x, c(NA, 8, 4, 2, 1)[i]), -3.5, 6, col = shades[i])
  legend("topright", c("normal", "t, df = 8", "t, df = 4", "t, df = 2", "t, df = 1"), col = shades, lty = 1, bty = "n")
}, 6, 3, c(3, 1, 1, 1))
draw("t_tail_18.svg", { frame(-4, 4, 0.4); area(t18, -4, -2.1); line(t18, -4, 4) }, 6, 2.6, c(3, 1, 1, 1))
draw("t_tails_20.svg", { frame(-4, 4, 0.4); area(t20, -4, -1.65); area(t20, 1.65, 4); line(t20, -4, 4) }, 6, 2.6, c(3, 1, 1, 1))
d <- c(1, 2, 3, 17, 18, 19, 20, 400, 500)
critical <- data.frame(df = d, tail_10 = qt(0.9, d), tail_5 = qt(0.95, d), tail_2_5 = qt(0.975, d), tail_1 = qt(0.99, d), tail_0_5 = qt(0.995, d))
with(critical, cat(sprintf("df %d: %.2f %.2f %.2f %.2f %.2f\n", df, tail_10, tail_5, tail_2_5, tail_1, tail_0_5), sep = ""))
cat(sprintf("t with 18 df below -2.10: %.4f; t with 20 df beyond 1.65 on both sides: %.4f\n", pt(-2.1, 18), 2 * pt(-1.65, 20)))

# Estimate a mean from a small sample.
# A mean with its confidence interval, and its test against a claimed value.
one_mean <- function(what, average, sd, n, claimed, level) {
  se <- sd / sqrt(n)
  t <- (average - claimed) / se
  margin <- qt(1 - (1 - level) / 2, n - 1) * se
  data.frame(what = what, n = n, mean = average, sd = sd, standard_error = se, claimed = claimed, t = t, df = n - 1, p = 2 * pt(-abs(t), n - 1), level = level, lower = average - margin, upper = average + margin)
}
tell <- function(r) with(r, cat(sprintf("%s: mean %.4f, %.0f%% %.4f to %.4f; against %s: t = %.2f, df %.0f, p = %.2e\n", what, mean, 100 * level, lower, upper, claimed, t, df, p), sep = ""))
small <- rbind(one_mean("mercury in dolphins", 4.4, 2.3, 19, 0.5, 0.95), one_mean("mercury in white croaker", 0.287, 0.069, 15, 0.5, 0.9), one_mean("sleep in New York", 7.73, 0.77, 25, 8, 0.9))
tell(small)
cat(sprintf("New Yorkers sleep less than 8 hours: one-sided p = %.4f\n", pt(small$t[3], 24)))

# Compare each swimmer with themselves.
swim <- read.csv("data/swim.csv")
wet <- swim$wet.suit.velocity
dry <- swim$swim.suit.velocity
gains <- wet - dry
draw("swim_dots.svg", stripchart(round(gains, 2), method = "stack", offset = 0.6, at = 0.7, pch = 19, cex = 1.5, col = blue, xlim = c(0.04, 0.12), xlab = "Difference in swim velocity (m/s)"), 6, 2, c(4.5, 1, 1, 1))
on_values <- function(what, values, claimed, level) one_mean(what, mean(values), sd(values), length(values), claimed, level)
swimmers <- on_values("wetsuit minus swimsuit (m/s)", gains, 0, 0.95)
tell(swimmers)
builtin <- t.test(wet, dry, paired = TRUE)
cat(sprintf("t.test: t = %.2f, p = %.2e\n", builtin$statistic, builtin$p.value))

# Compare two separate groups.
# The difference of two means, each group with its own SD (Welch's t-test).
two_means <- function(what, a, b, level) {
  test <- t.test(a, b, conf.level = level)
  data.frame(what = what, mean_1 = mean(a), sd_1 = sd(a), n_1 = length(a), mean_2 = mean(b), sd_2 = sd(b), n_2 = length(b), difference = mean(a) - mean(b), standard_error = test$stderr,
    t = test$statistic, df = test$parameter, p = test$p.value, level = level, lower = test$conf.int[1], upper = test$conf.int[2], row.names = NULL)
}
tell_two <- function(r) with(r, cat(sprintf("%s: %.2f (SD %.2f, n %d) and %.2f (SD %.2f, n %d), difference %.2f, %.0f%% %.2f to %.2f, t = %.2f, df %.2f, p = %.2e\n", what, mean_1, sd_1, n_1, mean_2, sd_2, n_2, difference, 100 * level, lower, upper, t, df, p), sep = ""))
sheep <- read.csv("data/stem_cell.csv")
change <- function(group) with(sheep[sheep$trmt == group, ], after - before)
cells <- change("esc")
control <- change("ctrl")
hists(list(list("Embryonic stem cells", cells, -10, 2.5, 10), list("Control", control, -10, 2.5, 10)), 1, "Change in heart pumping function (%)", "stem_cells.svg", height = 4.8, ylim = c(0, 3.5))
hearts <- two_means("stem cells and control", cells, control, 0.95)
tell_two(hearts)
cat(sprintf("by hand, with df 8: %.2f to %.2f\n", hearts$difference - qt(0.975, 8) * hearts$standard_error, hearts$difference + qt(0.975, 8) * hearts$standard_error))

# Compare birth weights.
births <- read.csv("data/births.csv")
smokers <- births$weight[births$smoke == "smoker"]
others <- births$weight[births$smoke == "nonsmoker"]
hists(list(list("Mother smoked", smokers, 0, 1, 11), list("Mother did not smoke", others, 0, 1, 11)), 1, "Newborn weight (lbs)", "birth_weights.svg", height = 4.8)
babies <- two_means("newborns of nonsmokers and smokers (lbs)", others, smokers, 0.95)
tell_two(babies)

# Keep pairs together.
unpaired <- two_means("wetsuit and swimsuit, as if unpaired", wet, dry, 0.95)
tell_two(unpaired)
cat(sprintf("standard error: %.4f for pairs, %.4f without them\n", swimmers$standard_error, unpaired$standard_error))

# Look for discrimination in disability support.
ethnicities <- c("Hispanic", "White not Hispanic")
dds <- subset(read.csv("data/dds.discr.csv"), ethnicity %in% ethnicities)
dds$log_expenditures <- log(dds$expenditures)
aged <- function(cohort) dds[dds$age.cohort == cohort, ]
boxes(dds, "ethnicity", ethnicities, "log_expenditures", "Log expenditures (log(USD))", "dds_log.svg", 6)
boxes(aged("13-17"), "ethnicity", ethnicities, "expenditures", "Expenditures (USD)", "dds_13_17.svg", 4.8)
boxes(aged("22-50"), "ethnicity", ethnicities, "expenditures", "Expenditures (USD)", "dds_22_50.svg", 4.8)
by_ethnicity <- function(what, people, column) two_means(what, people[people$ethnicity == "Hispanic", column], people[people$ethnicity == "White not Hispanic", column], 0.95)
support <- rbind(by_ethnicity("log expenditures, all ages", dds, "log_expenditures"), by_ethnicity("expenditures, ages 13-17", aged("13-17"), "expenditures"), by_ethnicity("expenditures, ages 22-50", aged("22-50"), "expenditures"))
tell_two(support)
# Groups with the same SD can share one estimate of it.
shared <- t.test(cells, control, var.equal = TRUE)
cat(sprintf("stem cells, pooled SD: t = %.3f, df %.0f, p = %.5f\n", shared$statistic, shared$parameter, shared$p.value))

# Plan a study with enough power.
error_of <- function(n) sqrt(2 * 12^2 / n)
# The chance of a result beyond the lower limit when the true difference is -3.
power_of <- function(n) pnorm(-qnorm(0.975) + 3 / error_of(n))
n <- c(100, 500, 251, 252)
cat(sprintf("%.0f per group: standard error %.2f, limits at %.2f, power %.4f\n", n, error_of(n), qnorm(0.975) * error_of(n), power_of(n)), sep = "")
# The curves for a true difference of 0 and of -3, and the limits of the rejection region.
bells <- function(n, parts, file) draw(file, {
  se <- error_of(n)
  nothing <- function(x) dnorm(x, 0, se)
  real <- function(x) dnorm(x, -3, se)
  limit <- qnorm(0.975) * se
  top <- nothing(0)
  frame(-10, 10, top, "Difference of the means (mmHg)", xaxt = "n")
  axis(1, seq(-9, 9, 3))
  if ("real" %in% parts) {
    area(real, -10, -limit, "#F7B5A6")
    line(real, -10, 10, col = red)
    text(-6.4, top * 0.9, "true difference -3", col = red)
  }
  line(nothing, -10, 10, col = blue)
  text(5.8, top * 0.9, "no difference", col = blue)
  if ("limits" %in% parts) segments(c(-limit, limit), 0, c(-limit, limit), top * 0.95, lty = 3)
  if ("words" %in% parts) text(c(-6, 0, 6), top * 0.35, c("reject", "do not reject", "reject"))
  if ("gaps" %in% parts) {
    segments(c(-3, -limit), top * c(0.12, 0.06), c(-limit, 0), col = c("#4C721D", "black"))
    text(c(-3.9, 0.9), top * c(0.12, 0.06), c("0.84 SE", "1.96 SE"), col = c("#4C721D", "black"))
  }
}, 7, 2.6, c(4.2, 1, 0.5, 1))
bells(100, "null", "power_null.svg")
bells(100, c("limits", "words"), "power_limits.svg")
bells(100, c("real", "limits"), "power_100.svg")
bells(500, c("real", "limits"), "power_500.svg")
bells(252, c("real", "limits", "gaps"), "power_80.svg")
draw("power_curve.svg", {
  sizes <- 20 * 250^(0:200 / 200)
  plot(sizes, power_of(sizes), type = "l", log = "x", ylim = c(0, 1), lwd = 2, col = blue, xlab = "Sample size per group", ylab = "Power")
  abline(h = 0.8, lty = 2)
}, 7)
# The size of each group, from the normal formula and from the t distribution.
study <- function(what, difference, sd, power) data.frame(what = what, difference = difference, sd = sd, power = power, n_normal = 2 * sd^2 * (qnorm(0.975) + qnorm(power))^2 / difference^2, n_t = power.t.test(delta = difference, sd = sd, power = power, tol = 1e-10)$n)
studies <- rbind(study("blood pressure (mmHg)", 3, 12, 0.8), study("surveys completed", 0.5, 2.2, 0.8), study("corn (lbs per plot)", 40, 94, 0.9))
with(studies, cat(sprintf("%s: %.2f per group from the normal formula, %.2f from t\n", what, n_normal, n_t), sep = ""))

# Compare several groups at once.
toy <- read.csv("data/toy_anova.csv")
draw("toy_groups.svg", stripchart(outcome ~ factor(group, c("I", "II", "III", "IV", "V", "VI")), data = toy, vertical = TRUE, pch = 19, col = adjustcolor(blue, 0.4), ylab = "Outcome"))
famuss <- read.csv("data/famuss.csv")
genotypes <- c("CC", "CT", "TT")
strength <- lapply(genotypes, function(g) famuss$ndrm.ch[famuss$actn3.r577x == g])
boxes(famuss, "actn3.r577x", genotypes, "ndrm.ch", "Change in arm strength (%)", "famuss_boxes.svg", 4.5)
cat(sprintf("%s: n %d, mean %.2f, SD %.2f\n", genotypes, lengths(strength), sapply(strength, mean), sapply(strength, sd)), sep = "")
draw("famuss_qq.svg", for (i in 1:3) {
  qqnorm(strength[[i]], main = genotypes[i], font.main = 1, pch = 19, cex = 0.7, col = blue, ylim = c(-30, 250), xlab = "Theoretical quantiles", ylab = "Change in arm strength (%)")
  qqline(strength[[i]])
}, 7.2, 3.2, c(4.2, 4.2, 2, 0.5), mfrow = c(1, 3))
variances <- function(what, groups) {
  a <- anova(lm(unlist(groups) ~ factor(rep(seq_along(groups), lengths(groups)))))
  data.frame(what = what, n = sum(lengths(groups)), df_1 = a$Df[1], df_2 = a$Df[2], ss_1 = a$`Sum Sq`[1], ss_2 = a$`Sum Sq`[2], ms_1 = a$`Mean Sq`[1], ms_2 = a$`Mean Sq`[2], f = a$`F value`[1], p = a$`Pr(>F)`[1])
}
tell_f <- function(a) with(a, cat(sprintf("%s: MSG %.4f, MSE %.4f, F = %.3f with %.0f and %.0f df, p = %.4f\n", what, ms_1, ms_2, f, df_1, df_2, p), sep = ""))
muscle <- variances("arm strength by genotype", strength)
tell_f(muscle)
f_density <- function(x) df(x, 2, 592)
draw("f_curve.svg", { frame(0, 6, 1, "F"); area(f_density, muscle$f, 6); line(f_density, 0, 6) }, 6, 2.6, c(4.2, 1, 0.5, 1))

# Find out which groups differ.
# Every pair of groups, with the SD shared by all groups.
pairs_of <- function(what, names, groups) {
  within <- variances(what, groups)
  pairs <- combn(length(names), 2)
  a <- groups[pairs[1, ]]
  b <- groups[pairs[2, ]]
  difference <- sapply(a, mean) - sapply(b, mean)
  t <- difference / sqrt(within$ms_2 * (1 / lengths(a) + 1 / lengths(b)))
  p <- 2 * pt(-abs(t), within$df_2)
  data.frame(what = paste(names[pairs[1, ]], "and", names[pairs[2, ]]), difference = difference, t = t, p = p, p_bonferroni = p.adjust(p, "bonferroni"))
}
tell_pair <- function(r) with(r, cat(sprintf("%s: difference %.2f, t = %.2f, p = %.3f, times the number of pairs %.3f\n", what, difference, t, p, p_bonferroni), sep = ""))
genotype_pairs <- pairs_of("arm strength", genotypes, strength)
cat(sprintf("shared SD %.2f, each p-value to compare with %.4f\n", sqrt(muscle$ms_2), 0.05 / 3))
tell_pair(genotype_pairs)

# Practise on pairs.
climate <- read.csv("data/climate70.csv")
warmer <- climate$dx90_2018 - climate$dx90_1948
hists(list(list("", warmer, -70, 10, 13)), 1, "Days above 90 °F, 2018 minus 1948", "climate_days.svg")
students <- read.csv("data/hsb2.csv")
draw("reading_writing.svg", {
  boxplot(students$read, students$write, names = c("reading", "writing"), ylab = "Score", col = "white")
  points(rep(1:2, each = 200), c(students$read, students$write), pch = 19, cex = 0.8, col = adjustcolor(blue, 0.25))
}, 4.2)
reading_gap <- students$read - students$write
hists(list(list("", reading_gap, -25, 5, 10)), 1, "Reading minus writing score", "reading_minus_writing.svg")
gifted <- read.csv("data/gifted.csv")
parents <- gifted$motheriq - gifted$fatheriq
hists(list(list("Mother's IQ", gifted$motheriq, 100, 5, 8), list("Father's IQ", gifted$fatheriq, 105, 2.5, 10), list("Difference", parents, -20, 5, 8)), 3, "", "gifted_iq.svg", 7.2, 3)
fridays <- function(kind) transform(subset(read.csv("data/friday.csv"), type == kind), gap = sixth - thirteenth)
traffic <- fridays("traffic")
accidents <- fridays("accident")
hists(list(list("Friday the 6th", traffic$sixth, 115000, 5000, 6), list("Friday the 13th", traffic$thirteenth, 110000, 5000, 7), list("Difference", traffic$gap, 0, 1000, 5)), 3, "Cars", "friday_traffic.svg", 7.2, 3)
hists(list(list("Friday the 6th", accidents$sixth, 2, 2, 6), list("Friday the 13th", accidents$thirteenth, 2, 2, 6), list("Difference", accidents$gap, -8, 2, 6)), 3, "Admissions", "friday_accidents.svg", 7.2, 3)
prison <- read.csv("data/prison.csv")
lowered <- lapply(1:3, function(k) prison[[paste0("pre_trt", k)]] - prison[[paste0("post_trt", k)]])
hists(lapply(1:3, function(i) list(paste("Treatment", i), lowered[[i]], -30, 10, 8)), 3, "Drop in score", "prison_scores.svg", 7.2, 3)
paired <- rbind(on_values("days above 90 F, 2018 minus 1948", warmer, 0, 0.9), on_values("reading minus writing score", reading_gap, 0, 0.95), on_values("mother's minus father's IQ", parents, 0, 0.95),
  on_values("cars, 6th minus 13th", traffic$gap, 0, 0.95), on_values("admissions, 6th minus 13th", accidents$gap, 0, 0.95), do.call(rbind, lapply(1:3, function(i) on_values(paste("drop in score, treatment", i), lowered[[i]], 0, 0.95))))
tell(paired)

# Practise on two groups.
# The rows R drew at random for the book, counted from 1.
diamonds <- read.csv("data/diamonds.csv")
diamonds$point_price <- diamonds$price / (diamonds$carat * 100)
one_carat <- diamonds$point_price[c(7887, 15881, 9680, 17965, 19522, 3197, 11568, 18217, 12021, 10445, 20198, 10370, 14227, 12347, 4687, 18231, 7125, 2947, 8516, 19630, 17919, 14427, 13519)]
just_under <- diamonds$point_price[diamonds$carat == 0.99]
draw("diamonds.svg", boxplot(just_under, one_carat, names = c("0.99 carats", "1 carat"), ylab = "Price per point (US$)", col = pale), 4.2)
chicks <- read.csv("data/chickwts.csv")
feeds <- c("casein", "horsebean", "linseed", "meatmeal", "soybean", "sunflower")
fed <- function(feed) chicks$weight[chicks$feed == feed]
boxes(chicks, "feed", feeds, "weight", "Weight (g)", "chicks.svg", 7.2)
cars <- read.csv("data/fuel_eff.csv")
automatic <- c(983, 711, 242, 514, 690, 975, 581, 1010, 742, 111, 127, 857, 1059, 703, 860, 817, 800, 337, 575, 803, 990, 738, 607, 224, 941, 1087)
manual <- c(360, 161, 262, 1, 490, 667, 1046, 73, 672, 243, 24, 58, 106, 11, 232, 253, 911, 90, 523, 411, 525, 642, 321, 80, 188, 688)
draw("fuel_city.svg", boxplot(cars$city_mpg[automatic], cars$city_mpg[manual], names = c("automatic", "manual"), ylab = "City MPG", col = pale), 4.2)
draw("fuel_highway.svg", boxplot(cars$hwy_mpg[automatic], cars$hwy_mpg[manual], names = c("automatic", "manual"), ylab = "Highway MPG", col = pale), 4.2)
compared <- rbind(two_means("price per point, 0.99 and 1 carat (US$)", just_under, one_carat, 0.95), two_means("chicks on linseed and horsebean (g)", fed("linseed"), fed("horsebean"), 0.95), two_means("chicks on casein and soybean (g)", fed("casein"), fed("soybean"), 0.95),
  two_means("city MPG, manual and automatic", cars$city_mpg[manual], cars$city_mpg[automatic], 0.95), two_means("highway MPG, manual and automatic", cars$hwy_mpg[manual], cars$hwy_mpg[automatic], 0.98))
tell_two(compared)

# Practise on several groups.
split_by <- function(rows, group, levels, column) lapply(levels, function(l) rows[rows[[group]] == l, column])
survey <- subset(read.csv("data/survey.csv"), !is.na(gpa) & !is.na(major) & gpa <= 4)
majors <- c("arts and humanities", "natural sciences", "social sciences")
boxes(survey, "major", majors, "gpa", "GPA", "gpa_major.svg", 6.4)
workers <- subset(read.csv("data/gss2010.csv"), !is.na(hrs1) & !is.na(degree))
degrees <- c("LT HIGH SCHOOL", "HIGH SCHOOL", "JUNIOR COLLEGE", "BACHELOR", "GRADUATE")
boxes(workers, "degree", degrees, "hrs1", "Hours worked per week", "work_hours.svg", 9)
schools <- c("primary", "lower middle", "upper middle", "technical", "college")
families <- subset(read.csv("data/china.csv"), !is.na(gender) & !is.na(child_care) & !is.na(edu) & child_care != -99 & edu != 9)
families$school <- schools[families$edu]
boxes(families, "school", schools, "child_care", "Child care hours per week", "child_care.svg", 7.6)
several <- rbind(muscle, variances("chick weight by feed", split_by(chicks, "feed", feeds, "weight")), variances("GPA by major", split_by(survey, "major", majors, "gpa")), variances("work hours by degree", split_by(workers, "degree", degrees, "hrs1")),
  variances("child care hours by schooling", split_by(families, "school", schools, "child_care")), variances("drop in score by treatment", lowered))
tell_f(several)
treatment_pairs <- pairs_of("drop in score", c("treatment 1", "treatment 2", "treatment 3"), lowered)
tell_pair(treatment_pairs)

# Save the results.
save <- list(critical_t.csv = critical, one_mean.csv = rbind(small, swimmers, paired), two_means.csv = rbind(hearts, babies, unpaired, support, compared), studies.csv = studies, anova.csv = several, pairs.csv = rbind(genotype_pairs, treatment_pairs))
for (file in names(save)) write.csv(save[[file]], file, row.names = FALSE)
cat("saved 6 tables and 34 plots\n")
