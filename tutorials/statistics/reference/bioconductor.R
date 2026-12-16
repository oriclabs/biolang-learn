# The statistics tutorial with base R, which Bioconductor users use for
# statistics: the expected output. https://biolang.dev/docs/tutorials/statistics.html

# Step 1: read the file
trial <- read.csv("data/trial.csv")
groups <- split(trial, trial$group)[c("placebo", "low", "high")]
cat(sprintf("patients %d\n", nrow(trial)))
cat(paste(names(groups), sapply(groups, nrow)), fill = TRUE)

# Step 2: describe one column
after <- trial$after
cat(sprintf("mean %.2f median %.2f\n", mean(after), median(after)))
cat(sprintf("standard deviation %.2f\n", sd(after)))
cat(sprintf("middle half %.2f to %.2f\n", quantile(after, 0.25), quantile(after, 0.75)))

# Step 3: compare two groups
placebo <- groups$placebo$after
high <- groups$high$after
t <- t.test(high, placebo)
cat(sprintf("placebo mean %.2f high mean %.2f\n", mean(placebo), mean(high)))
cat(sprintf("difference %.2f p %.4f\n", mean(high) - mean(placebo), t$p.value))
cat(sprintf("95%% interval %.2f to %.2f\n", t$conf.int[1], t$conf.int[2]))

# Step 4: the same question, by rank
ranks <- wilcox.test(high, placebo)
cat(sprintf("U %.0f p %.4f\n", ranks$statistic, ranks$p.value))

# Step 5: before and after, in the same patients
before <- groups$high$before
change <- t.test(high, before, paired = TRUE)
cat(sprintf("mean change %.2f p %.4f\n", mean(high - before), change$p.value))

# Step 6: three groups at once
anova <- oneway.test(after ~ group, data = trial, var.equal = TRUE)
cat(sprintf("F %.2f p %.4f\n", anova$statistic, anova$p.value))

# Step 7: do two measurements go together?
cat(sprintf("Pearson %.3f\n", cor(after, trial$marker)))
cat(sprintf("Spearman %.3f\n", cor(after, trial$marker, method = "spearman")))

# Step 8: fit a line
line <- lm(after ~ dose, data = trial)
cat(sprintf("start %.2f per mg %.3f\n", coef(line)[1], coef(line)[2]))
cat(sprintf("R squared %.3f\n", summary(line)$r.squared))
cat(sprintf("at 15 mg %.2f\n", predict(line, data.frame(dose = 15))))

# Step 9: many tests
pvalues <- c(0.001, 0.012, 0.028, 0.045, 0.2)
adjusted <- p.adjust(pvalues, "BH")
cat(sprintf("adjusted %s\n", paste(sprintf("%.3f", adjusted), collapse = " ")))
cat(sprintf("below 0.05: %d before, %d after\n", sum(pvalues < 0.05), sum(adjusted < 0.05)))
