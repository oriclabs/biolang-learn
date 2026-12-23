# The course's own code (inference/association_tests.Rmd), and the tables the other programs write.
save <- function(t, file) write.csv(t, file, row.names = FALSE)

# Taste the tea.
guessed <- data.frame(right = 0:4, chance = dhyper(0:4, 4, 4, 4))
cat(sprintf("%d of 4 right: %.4f\n", guessed$right, guessed$chance), sep = "")
tab <- matrix(c(3, 1, 1, 3), 2, 2)
rownames(tab) <- c("Poured Before", "Poured After")
colnames(tab) <- c("Guessed before", "Guessed after")
tea <- fisher.test(tab, alternative = "greater")
cat(sprintf("3 or more right by guessing: p-value %.4f\n", tea$p.value))

# Count people in a table.
set.seed(1)
disease <- factor(c(rep(0, 180), rep(1, 20), rep(0, 40), rep(1, 10)),
                  labels = c("control", "cases"))
genotype <- factor(c(rep("AA/Aa", 200), rep("aa", 50)),
                   levels = c("AA/Aa", "aa"))
dat <- data.frame(disease, genotype)
dat <- dat[sample(nrow(dat)), ] # shuffle them up
tab <- table(genotype, disease)
cat(sprintf("%s: %d controls, %d cases\n", rownames(tab), tab[, 1], tab[, 2]), sep = "")

# Compare the odds.
ratio <- (tab[2, 2] / tab[2, 1]) / (tab[1, 2] / tab[1, 1])
cat(sprintf("odds of the disease: %.3f for aa, %.3f for AA/Aa; odds ratio %.2f\n", tab[2, 2] / tab[2, 1], tab[1, 2] / tab[1, 1], ratio))

# Compare with what chance expects.
p <- mean(disease == "cases")
expected <- rbind(c(1 - p, p) * sum(genotype == "AA/Aa"),
                  c(1 - p, p) * sum(genotype == "aa"))
dimnames(expected) <- dimnames(tab)
test <- chisq.test(tab)
cat(sprintf("expected cases: %.0f and %.0f; chi-square %.3f, p-value %.4f\n", expected[1, 2], expected[2, 2], test$statistic, test$p.value))
plain <- chisq.test(tab, correct = FALSE)
exact <- fisher.test(tab)
cat(sprintf("without the correction p-value %.4f; Fisher's exact test %.4f\n", plain$p.value, exact$p.value))

# Take ten times as many people.
growing <- data.frame(people = 250 * c(1, 2, 5, 10), odds_ratio = ratio, pvalue = sapply(c(1, 2, 5, 10), function(k) chisq.test(tab * k)$p.value))
with(growing, cat(sprintf("%.0f people: odds ratio %.2f, p-value %.2e\n", people, odds_ratio, pvalue), sep = ""))

# Give the odds ratio an interval.
fit <- glm(disease ~ genotype, family = "binomial", data = dat)
coeftab <- summary(fit)$coef
logit <- data.frame(term = c("intercept", "aa"), estimate = coeftab[, 1], error = coeftab[, 2], z = coeftab[, 3], pvalue = coeftab[, 4])
with(logit, cat(sprintf("%s: %.4f, standard error %.4f, z %.3f, p-value %.4f\n", term, estimate, error, z, pvalue), sep = ""))
ci <- coeftab[2, 1] + c(-2, 2) * coeftab[2, 2]
cat(sprintf("odds ratio %.2f, interval %.2f to %.2f\n", exp(coeftab[2, 1]), exp(ci)[1], exp(ci)[2]))

# Save the results.
save(guessed, "tea.csv")
save(growing, "growing.csv")
save(logit, "logit.csv")
save(data.frame(what = c("p-value of the tea test", "odds ratio", "chi-square", "p-value, chi-square", "p-value without the correction", "p-value, Fisher's exact test", "lower end", "upper end"),
                value = c(tea$p.value, ratio, test$statistic, test$p.value, plain$p.value, exact$p.value, exp(ci))), "tests.csv")
cat("saved tea.csv growing.csv logit.csv tests.csv\n")
