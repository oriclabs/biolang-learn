# The course's own code (inference/t-tests_in_practice.Rmd), the figure saved, and the tables the other programs write.
library(dplyr); library(rafalib)

# Read the weights.
dat <- read.csv("data/femaleMiceWeights.csv")
control <- filter(dat, Diet == "chow") %>% select(Bodyweight) %>% unlist
treatment <- filter(dat, Diet == "hf") %>% select(Bodyweight) %>% unlist
diff <- mean(treatment) - mean(control)
cat(sprintf("%d mice on high-fat food and %d on chow: a difference of %.3f g\n", length(treatment), length(control), diff))

# Divide the difference by its standard error.
cat(sprintf("standard error of the mean of the chow mice: %.3f g\n", sd(control) / sqrt(length(control))))
se <- sqrt(
  var(treatment) / length(treatment) +
  var(control) / length(control)
)
tstat <- diff / se
cat(sprintf("standard error of the difference: %.3f g; t = %.3f\n", se, tstat))

# Ask the normal curve.
righttail <- 1 - pnorm(abs(tstat))
lefttail <- pnorm(-abs(tstat))
pval <- lefttail + righttail
cat(sprintf("p-value by the normal curve: %.4f\n", pval))

# See whether the weights follow a normal curve.
svg("weights_qq.svg", 10.5, 5.25)
mypar(1, 2)
qqnorm(treatment, main = "High-fat food")
qqline(treatment, col = 2)
qqnorm(control, main = "Chow")
qqline(control, col = 2)
invisible(dev.off())

# Ask the t-distribution.
row <- function(what, r, n) data.frame(what, n_hf = n[1], n_chow = n[2], difference = unname(r$estimate[1] - r$estimate[2]), t = unname(r$statistic),
                                       df = unname(r$parameter), pvalue = r$p.value, low = r$conf.int[1], high = r$conf.int[2])
tell <- function(r) cat(sprintf("%s: t = %.4f, df = %.3f, p-value %.3e, 95%% interval %.3f to %.3f g\n", r$what, r$t, r$df, r$pvalue, r$low, r$high))
result <- t.test(treatment, control)
first <- row("24 females", result, c(length(treatment), length(control)))
tell(first)

# Run the test on all mice.
dat <- read.csv("data/mice_pheno.csv")
control <- filter(dat, Diet == "chow") %>% select(Bodyweight)
treatment <- filter(dat, Diet == "hf") %>% select(Bodyweight)
both <- row("all mice", t.test(treatment, control), c(sum(!is.na(treatment)), sum(!is.na(control))))
tell(both)
one_sex <- function(sex, what) {
  d <- filter(dat, Sex == sex & !is.na(Bodyweight))
  row(what, t.test(d$Bodyweight[d$Diet == "hf"], d$Bodyweight[d$Diet == "chow"]), c(sum(d$Diet == "hf"), sum(d$Diet == "chow")))
}
separate <- rbind(one_sex("F", "all females"), one_sex("M", "all males"))
for (i in 1:2) tell(separate[i, ])

# Save the results.
write.csv(rbind(first, both, separate), "tests.csv", row.names = FALSE)
write.csv(data.frame(what = c("difference", "standard error", "t", "p-value, normal curve", "p-value, t-distribution"), value = c(diff, se, tstat, pval, first$pvalue)), "steps.csv", row.names = FALSE)
cat("saved tests.csv steps.csv\n")
