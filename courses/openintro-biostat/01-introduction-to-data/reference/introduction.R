# The lesson in base R: the measures, tables and plots of the book's first chapter, drawn with
# hist(), barplot(), boxplot() and plot(), with the tables the other programs write. The book's
# own figures come from the same functions through its openintro package. The code is ours. Run
# from the lesson's folder, with data/ beside it.
read <- function(name) {
  place <- new.env()
  load(sprintf("data/%s.rda", name), envir = place)
  place[[name]]
}
blue <- "#569BBD"; red <- "#F05133"; green <- "#4C721D"; pale <- "#C6DEE9"
draw <- function(file, plot, width = 6, height = 4, margins = c(4.5, 4.5, 1, 1)) {
  svg(file, width = width, height = height)
  par(mar = margins)
  force(plot)
  invisible(dev.off())
}
histogram <- function(x, label, breaks, file)
  draw(file, hist(x, breaks = breaks, main = "", xlab = label, col = blue), height = 3.2)
bars <- function(x, label, file, width = 6)
  draw(file, barplot(table(x), xlab = label, ylab = "Frequency", col = blue), width = width, height = 3.2)
points_of <- function(x, y, xlab, ylab, file)
  draw(file, plot(x, y, xlab = xlab, ylab = ylab, pch = 19, col = adjustcolor(blue, 0.6)), height = 3.3)
stacked <- function(counts, colours, label, file)
  draw(file, {
    barplot(counts, col = colours, ylab = label)
    legend("topright", inset = c(-0.38, 0), xpd = TRUE, bty = "n", fill = rev(colours), legend = rev(rownames(counts)))
  }, margins = c(3, 4.5, 1, 9))
between <- function(formula, data, xlab, ylab, file, width = 6)
  draw(file, boxplot(formula, data = data, xlab = xlab, ylab = ylab, col = pale), width = width)
alone <- function(x, name, ylab, file, width = 4, height = 4)
  draw(file, boxplot(x, names = name, show.names = TRUE, ylab = ylab, col = pale), width = width, height = height)

# Did eating peanuts early prevent the allergy?
LEAP <- read("LEAP")
results <- table(LEAP$overall.V60.outcome, LEAP$treatment.group)
risks <- prop.table(results, 2)["FAIL OFC", ]
for (g in names(risks)) cat(sprintf("%s: %d of %d failed, %.3f\n", g, results["FAIL OFC", g], sum(results[, g]), risks[g]))
cat(sprintf("difference %.3f, relative risk %.2f\n", risks[1] - risks[2], risks[1] / risks[2]))
stacked(results, c(red, blue), "Children", "leap_counts.svg")
stacked(prop.table(results, 2), c(red, blue), "Proportion", "leap_proportions.svg")

# Look at a data matrix.
frog <- read("frog")
cat(sprintf("clutches %d variables %d: %s\n", nrow(frog), ncol(frog), paste(names(frog), collapse = " ")))
cat(sprintf("clutches without the mother's size %d\n", sum(is.na(frog$body.size))))

# Measure the centre and the spread.
volume <- frog$clutch.volume
measures <- function(scenario, v) data.frame(scenario, n = length(v), median = median(v), iqr = IQR(v), mean = mean(v), sd = sd(v))
clutches <- rbind(measures("all clutches", volume), measures("without the four largest", head(sort(volume), -4)))
with(clutches, cat(sprintf("%s: median %.1f IQR %.1f mean %.1f SD %.1f\n", scenario, median, iqr, mean, sd), sep = ""))
draw("clutch_dots.svg", {
  plot(volume, rep(0, length(volume)), xlab = "Clutch volume (mm³)", ylab = "", yaxt = "n", pch = 19, col = adjustcolor(blue, 0.4))
  abline(v = mean(volume), col = red)
}, height = 2)

# See the shape of a distribution.
binned <- table(cut(volume, seq(0, 2800, 200)))
cat(sprintf("clutches of 0-200, 200-400, 400-600, 600-800: %s\n", paste(binned[1:4], collapse = " ")))
histogram(volume, "Clutch volume (mm³)", seq(0, 2800, 200), "clutch_histogram.svg")
upper <- quantile(volume, 0.75) + 1.5 * IQR(volume)
cat(sprintf("whiskers may reach %.1f; %d clutches lie beyond\n", upper, sum(volume > upper)))
alone(volume, "clutches", "Clutch volume (mm³)", "clutch_boxplot.svg")
# One, two and three peaks, from evenly spaced quantiles of normal curves.
bell <- function(n, centre, sd) qnorm((seq_len(n) - 0.5) / n, centre, sd)
shapes <- list(unimodal = bell(60, 10, 3), bimodal = c(bell(30, 6, 1.5), bell(40, 16, 2)),
               multimodal = c(bell(25, 3, 1), bell(35, 11, 1), bell(40, 18, 1.4)))
draw("shapes.svg", {
  par(mfrow = c(1, 3), mar = c(3, 4, 2, 1))
  for (s in names(shapes)) hist(shapes[[s]], breaks = seq(0, 24, 2), main = s, xlab = "", col = blue)
}, height = 2.6)
famuss <- read("famuss")
histogram(famuss$height, "Height (in)", seq(56, 80, 2), "height_histogram.svg")
alone(famuss$height, "people", "Height (in)", "height_boxplot.svg")

# Transform skewed data.
countries <- read("wdi.2011")
income <- log(countries$gdp.per.capita); life <- log(countries$life.expect)
histogram(countries$gdp.per.capita, "Income per person (USD)", seq(0, 180000, 20000), "income_histogram.svg")
histogram(income, "Income per person (log USD)", seq(5, 12.5, 0.5), "income_log_histogram.svg")
centre <- mean(income); spread <- sd(income)
cat(sprintf("log income: mean %.2f SD %.2f; one SD either side is $%.0f to $%.0f\n", centre, spread, exp(centre - spread), exp(centre + spread)))
within <- function(k) mean(abs(income - centre) <= k * spread)
cat(sprintf("countries within one SD %.2f, within two %.2f\n", within(1), within(2)))

# Summarize a categorical variable.
kinds <- table(famuss$actn3.r577x)
cat(paste(sprintf("%s %d (%.3f)", names(kinds), kinds, prop.table(kinds)), collapse = ", "), "\n", sep = "")
bars(famuss$actn3.r577x, "Genotype", "genotype_counts.svg")
draw("genotype_proportions.svg", barplot(prop.table(kinds), xlab = "Genotype", ylab = "Proportion", col = blue), height = 3.2)

# Compare two numerical variables.
measured <- frog[!is.na(frog$body.size), ]
points_of(measured$body.size, measured$clutch.volume, "Mother's body size (cm)", "Clutch volume (mm³)", "volume_by_size.svg")
adults <- read("nhanes.samp.adult.500")
adults <- adults[complete.cases(adults[, c("Height", "Weight", "BMI")]), ]
points_of(adults$Height, adults$Weight, "Height (cm)", "Weight (kg)", "weight_by_height.svg")
points_of(adults$Height, adults$BMI, "Height (cm)", "BMI", "bmi_by_height.svg")
points_of(countries$gdp.per.capita, countries$life.expect, "Income per person (USD)", "Life expectancy (years)", "life_by_income.svg")
points_of(income, life, "Income per person (log USD)", "Life expectancy (log years)", "life_by_income_log.svg")
points_of(1:3, c(5, 4, 0), "x", "y", "three_points.svg")
correlations <- data.frame(
  pair = c("x and y of three points", "clutch volume and body size", "weight and height", "BMI and height", "log life expectancy and log income"),
  r = c(cor(1:3, c(5, 4, 0)), cor(measured$body.size, measured$clutch.volume), cor(adults$Height, adults$Weight),
        cor(adults$Height, adults$BMI), cor(income, life)))
with(correlations, cat(sprintf("r of %s %.2f\n", pair, r), sep = ""))
# Eight clouds of points: the same x, and noise that is spread evenly but in mixed order.
across <- (0:49 + 0.5) / 50
noise <- qnorm(((0:49) * 0.6180339887498949 + 0.5) %% 1)
clouds <- c()
draw("correlations.svg", {
  par(mfrow = c(2, 4), mar = c(2.5, 2.5, 2, 0.5))
  for (slope in c(1, -1)) for (size in c(2, 0.45, 0.12, 0)) {
    y <- slope * across + size * noise
    clouds <- c(clouds, sprintf("r = %.2f", cor(across, y)))
    plot(across, scale(y), main = tail(clouds, 1), xlab = "", ylab = "", pch = 19, col = adjustcolor(blue, 0.6))
  }
})
cat(sprintf("clouds %s\n", paste(clouds, collapse = ", ")))

# Compare two categorical variables.
counts <- table(famuss$race, famuss$actn3.r577x)
shares <- prop.table(counts, 1)
genotypes <- data.frame(race = rownames(counts), CC = counts[, "CC"], CT = counts[, "CT"], TT = counts[, "TT"], people = rowSums(counts),
                        CC_share = shares[, "CC"], CT_share = shares[, "CT"], TT_share = shares[, "TT"])
with(genotypes, cat(sprintf("%s: CC %.3f CT %.3f TT %.3f of %d\n", race, CC_share, CT_share, TT_share, people), sep = ""))
# barplot() stacks from the bottom up, so the rows go in backwards to read as the legend.
up <- function(m) m[rev(seq_len(nrow(m))), ]
race_colours <- c("#F4DC00", red, blue, green, "#8A8A8A")
stacked(up(counts), rev(race_colours), "People", "genotype_race.svg")
stacked(up(prop.table(counts, 2)), rev(race_colours), "Proportion", "genotype_race_share.svg")
stacked(up(t(counts)), rev(c(blue, green, red)), "People", "race_genotype.svg")
stacked(up(prop.table(t(counts), 2)), rev(c(blue, green, red)), "Proportion", "race_genotype_share.svg")

# Compare a number across groups.
between(ndrm.ch ~ actn3.r577x, famuss, "Genotype", "Change in non-dominant arm strength (%)", "strength_by_genotype.svg")
spans <- range(famuss$ndrm.ch)
draw("strength_curves.svg", {
  curves <- lapply(names(kinds), function(g) density(famuss$ndrm.ch[famuss$actn3.r577x == g], from = spans[1], to = spans[2]))
  plot(NULL, xlim = spans, ylim = c(0, max(sapply(curves, function(d) max(d$y)))), xlab = "Change in non-dominant arm strength (%)", ylab = "Density")
  for (i in 1:3) lines(curves[[i]], col = c(blue, green, red)[i])
  legend("topright", legend = names(kinds), col = c(blue, green, red), lty = 1, bty = "n")
})
changes <- tapply(famuss$ndrm.ch, famuss$actn3.r577x, median)
cat(paste(sprintf("%s median change %.1f%%", names(changes), changes), collapse = ", "), "\n", sep = "")
frog$site <- as.integer(as.numeric(gsub(",", "", frog$altitude)))
between(clutch.volume ~ site, frog, "Altitude (m)", "Clutch volume (mm³)", "volume_by_altitude.svg")

# Case study: were disability funds shared unfairly?
dds <- read("dds.discr")
cat(sprintf("expenditures: quartiles %s\n", paste(sprintf("%.0f", quantile(dds$expenditures, c(0.25, 0.5, 0.75))), collapse = " ")))
histogram(dds$expenditures, "Expenditures (USD)", seq(0, 80000, 5000), "dds_expenditures.svg")
histogram(dds$age, "Age (years)", seq(0, 100, 10), "dds_age.svg")
bars(dds$age.cohort, "Age (years)", "dds_cohorts.svg")
bars(dds$ethnicity, "", "dds_ethnicity.svg", width = 10)
bars(dds$gender, "Gender", "dds_gender.svg")
between(expenditures ~ age.cohort, dds, "Age (years)", "Expenditures (USD)", "dds_by_age.svg")
between(expenditures ~ ethnicity, dds, "", "Expenditures (USD)", "dds_by_ethnicity.svg", width = 10)
between(expenditures ~ gender, dds, "Gender", "Expenditures (USD)", "dds_by_gender.svg")
two <- droplevels(dds[dds$ethnicity %in% c("Hispanic", "White not Hispanic"), ])
between(expenditures ~ ethnicity, two, "Ethnicity", "Expenditures (USD)", "dds_two_groups.svg")
hispanic <- two[two$ethnicity == "Hispanic", ]; white <- two[two$ethnicity == "White not Hispanic", ]
cat(sprintf("mean expenditures: Hispanic %.0f, White not Hispanic %.0f\n", mean(hispanic$expenditures), mean(white$expenditures)))
bars(hispanic$age.cohort, "Age (years)", "dds_hispanic_cohorts.svg")
bars(white$age.cohort, "Age (years)", "dds_white_cohorts.svg")
average <- function(d) as.vector(tapply(d$expenditures, d$age.cohort, mean))
expenditures <- data.frame(cohort = levels(dds$age.cohort), hispanic = as.vector(table(hispanic$age.cohort)), white = as.vector(table(white$age.cohort)),
                           hispanic_mean = average(hispanic), white_mean = average(white), difference = average(white) - average(hispanic))
with(expenditures, cat(sprintf("%s: %d and %d people, mean %.0f and %.0f, difference %.0f\n", cohort, hispanic, white, hispanic_mean, white_mean, difference), sep = ""))

# Case study: which leukemia does a patient have?
gap <- function(values, aml) colMeans(values[aml, ]) - colMeans(values[!aml, ])
small <- read("golub.small")
small_gaps <- gap(as.matrix(small[, LETTERS[1:10]]), small$cancer == "aml")
cat(sprintf("difference in means, AML less ALL: %s\n", paste(sprintf("%s %.0f", names(small_gaps), small_gaps), collapse = ", ")))
difference <- "Difference in mean expression (AML - ALL)"
histogram(small_gaps, difference, seq(-4000, 10000, 2000), "small_histogram.svg")
alone(small_gaps, "genes", difference, "small_boxplot.svg")
training <- read("golub.train")
expression <- as.matrix(training[, -(1:6)])
aml <- training$cancer == "aml"
aml_mean <- colMeans(expression[aml, ]); all_mean <- colMeans(expression[!aml, ])
gaps <- aml_mean - all_mean
quarters <- quantile(gaps, c(0.25, 0.75)); reach <- 1.5 * diff(quarters)
cat(sprintf("%d genes, %d AML of %d patients; %d outliers\n", length(gaps), sum(aml), nrow(training), sum(gaps < quarters[1] - reach | gaps > quarters[2] + reach)))
histogram(gaps, difference, seq(-12000, 20000, 1000), "genes_histogram.svg")
alone(gaps, "genes", difference, "genes_boxplot.svg", height = 5.2)
# The five genes furthest up and the five furthest down each cast a vote.
ranked <- names(sort(gaps, decreasing = TRUE))
voters <- c(head(ranked, 5), rev(tail(ranked, 5)))
midpoint <- (aml_mean + all_mean) / 2
for (g in voters) cat(sprintf("%s AML %.0f ALL %.0f midpoint %.0f\n", g, aml_mean[g], all_mean[g], midpoint[g]))
patients <- read("golub.test")
leukemia <- do.call(rbind, lapply(seq_len(nrow(patients)), function(i) {
  value <- unlist(patients[i, voters])
  # A vote goes to the nearer mean, and weighs as much as the patient's distance from the midpoint.
  for_aml <- abs(value - aml_mean[voters]) < abs(value - all_mean[voters])
  weight <- abs(value - midpoint[voters])
  data.frame(patient = i, actual = as.character(patients$cancer[i]), aml_votes = sum(weight[for_aml]), all_votes = sum(weight[!for_aml]))
}))
leukemia$prediction <- ifelse(leukemia$aml_votes > leukemia$all_votes, "aml", "all")
with(leukemia, cat(sprintf("patient %d: votes AML %.0f ALL %.0f, predicted %s, actual %s\n", patient, aml_votes, all_votes, prediction, actual), sep = ""))

# Case study: which plant answers the cold more strongly?
arenosa <- read("arenosa")
groups <- c("KA NV" = "ka.nv", "KA V" = "ka.v", "TBG NV" = "tbg.nv", "TBG V" = "tbg.v")
means <- sapply(groups, function(g) rowMeans(arenosa[, paste0(g, ".", 1:3)]))
draw("cold_expression.svg", boxplot(means, ylab = "Transcripts", col = pale))
draw("cold_expression_log.svg", boxplot(lapply(as.data.frame(means, check.names = FALSE), function(v) log(v[v > 0])), ylab = "Transcripts (log)", col = pale))
# How many times the cold changes a gene, on a log2 scale: 1 is twice as much.
ok <- means[, "KA NV"] > 0
answers <- list(TBG = log2(means[ok, "TBG V"] / means[ok, "TBG NV"]), KA = log2(means[ok, "KA V"] / means[ok, "KA NV"]))
cat(sprintf("%d genes, %d without a KA ratio\n", nrow(means), sum(!ok)))
cold <- data.frame(population = names(answers), median = sapply(answers, median), q1 = sapply(answers, quantile, 0.25),
                   q3 = sapply(answers, quantile, 0.75), max = sapply(answers, max))
with(cold, cat(sprintf("%s: median log2 ratio %.2f, middle half %.2f to %.2f, largest %.2f\n", population, median, q1, q3, max), sep = ""))
draw("cold_response.svg", boxplot(answers, ylab = "log2 expression ratio, cold / not", col = pale))

# Save the results.
write.csv(clutches, "clutches.csv", row.names = FALSE)
write.csv(correlations, "correlations.csv", row.names = FALSE)
write.csv(genotypes, "genotypes.csv", row.names = FALSE)
write.csv(expenditures, "expenditures.csv", row.names = FALSE)
write.csv(leukemia, "leukemia.csv", row.names = FALSE)
write.csv(cold, "cold.csv", row.names = FALSE)
cat("saved 6 tables and 44 plots\n")
