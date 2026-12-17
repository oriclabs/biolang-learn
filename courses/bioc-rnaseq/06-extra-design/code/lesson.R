# Extra exploration of design matrices: how a formula such as ~ sex * tissue becomes the
# columns of a design, what each group's fitted value is made of, and how the same question is
# asked of differently built designs, with the samples of GSE96870 (Blackmore and others, 2017):
# cerebellum and spinal cord of female and male mice, before and 4 and 8 days after infection.
library(biolang)

# Read the sample table.
# BioLang reads the file and builds the designs; base R holds the tables.
meta <- bl$read_csv("data/GSE96870_coldata_all.csv")
cat(sprintf("samples %d\n", nrow(meta)))
tally <- function(t, a, b) {
  n <- table(paste(t[[a]], t[[b]]))
  for (k in sort(names(n), method = "radix")) cat(sprintf("  %s: %d\n", k, n[[k]]))
}
tally(meta, "time", "infection")
tally(meta, "age", "organism")
combination <- sprintf("sex=%s, time=%s, tissue=%s", meta$sex, meta$time, meta$tissue)
n <- table(combination)
cooccurrence <- data.frame(combination = sort(names(n), method = "radix"))
cooccurrence$samples <- as.integer(n[cooccurrence$combination])
for (i in seq_len(nrow(cooccurrence))) cat(sprintf("  %s: %d\n", cooccurrence$combination[i], cooccurrence$samples[i]))

# What each group's fitted value is made of: the coefficients its rows of the design use, as
# ExploreModelMatrix writes them. The design is a table: the sample, then a column per coefficient.
# The variables of a group are named in alphabetical order.
fitted_of <- function(name, data, d, vars) {
  coefs <- setdiff(names(d), "name")
  keys <- sort(vars, method = "radix")
  combination <- apply(sapply(keys, function(v) paste0(v, "=", data[[v]])), 1, paste, collapse = ", ")
  if (length(keys) == 1) combination <- paste0(keys, "=", data[[keys]])
  fitted <- vapply(seq_len(nrow(data)), function(i) {
    w <- unlist(d[i, coefs])
    if (any(w != 0 & w != 1)) stop(name, ": weight other than 1")
    paste(coefs[w != 0], collapse = " + ")
  }, "")
  groups <- sort(unique(combination), method = "radix")
  out <- data.frame(key = paste0(name, ": ", groups), fitted = fitted[match(groups, combination)],
                    samples = as.integer(table(combination)[groups]))
  cat(sprintf("%s: %s\n", name, paste(coefs, collapse = " ")))
  for (i in seq_len(nrow(out))) cat(sprintf("  %s: %s (%d)\n", out$key[i], out$fitted[i], out$samples[i]))
  out
}
design_of <- function(data, formula) as.data.frame(bl$to_table(bl$model_matrix(data, formula, list(rows = "sample"))), check.names = FALSE)
# A number used as a category, written factor(mouse), is named as R names a factor column.
as_category <- function(d, column) { names(d) <- sub(sprintf("factor(%s)", column), column, names(d), fixed = TRUE); d }

# Compare males and females.
# Uninfected spinal cord: an intercept for the females, and the difference of the males.
meta_noninf_spc <- meta[meta$time == "Day0" & meta$tissue == "Spinalcord", ]
cat(sprintf("uninfected spinal cord %d\n", nrow(meta_noninf_spc)))
f1 <- fitted_of("sex", meta_noninf_spc, design_of(meta_noninf_spc, "~ sex"), "sex")

# Leave out the intercept.
# Then each sex has a coefficient of its own.
f2 <- fitted_of("sex_noint", meta_noninf_spc, design_of(meta_noninf_spc, "~ 0 + sex"), "sex")

# Compare the days.
# Male spinal cord: day 0 is the intercept; day 4 and day 8 are differences from it.
meta_male_spc <- meta[meta$sex == "Male" & meta$tissue == "Spinalcord", ]
cat(sprintf("male spinal cord %d\n", nrow(meta_male_spc)))
f3 <- fitted_of("time", meta_male_spc, design_of(meta_male_spc, "~ time"), "time")

# Two factors.
# Uninfected samples of both tissues: each factor adds its own difference.
meta_noninf <- meta[meta$time == "Day0", ]
cat(sprintf("uninfected %d\n", nrow(meta_noninf)))
f4 <- fitted_of("sex_tissue", meta_noninf, design_of(meta_noninf, "~ sex + tissue"), c("sex", "tissue"))

# Two factors and their interaction.
# The male spinal cord gets one more coefficient: how much the tissue difference differs in males.
f5 <- fitted_of("sex_tissue_int", meta_noninf, design_of(meta_noninf, "~ sex * tissue"), c("sex", "tissue"))

# One factor of the combinations.
# The same four groups, each with its own coefficient.
meta_combined <- meta_noninf
meta_combined$sex_tissue <- paste0(meta_combined$sex, "_", meta_combined$tissue)
f6 <- fitted_of("sex_tissue_combined", meta_combined, design_of(meta_combined, "~ 0 + sex_tissue"), "sex_tissue")

# Paired samples.
# Uninfected females, both tissues of each mouse: a coefficient per mouse, and the tissue
# difference within the mice.
meta_fem_day0 <- meta[meta$sex == "Female" & meta$time == "Day0", ]
cat(sprintf("uninfected females %d\n", nrow(meta_fem_day0)))
f7 <- fitted_of("paired", meta_fem_day0, as_category(design_of(meta_fem_day0, "~ factor(mouse) + tissue"), "mouse"),
                c("mouse", "tissue"))

# Compare within and between mice.
# Females at day 0 and day 4: a coefficient per mouse, and the spinal cord's difference from
# the cerebellum at each day, built by hand as two more columns.
meta_fem_day04 <- meta[meta$sex == "Female" & meta$time %in% c("Day0", "Day4"), ]
cat(sprintf("females at day 0 and 4 %d\n", nrow(meta_fem_day04)))
within <- as_category(design_of(meta_fem_day04, "~ factor(mouse)"), "mouse")
within[["Spc.Day0"]] <- as.integer(meta_fem_day04$tissue == "Spinalcord" & meta_fem_day04$time == "Day0")
within[["Spc.Day4"]] <- as.integer(meta_fem_day04$tissue == "Spinalcord" & meta_fem_day04$time == "Day4")
f8 <- fitted_of("within_between", meta_fem_day04, within, c("mouse", "time", "tissue"))

# Read the counts.
# The cerebellum samples, ordered and filtered as in the earlier lessons.
counts_all <- bl$read_csv("data/GSE96870_counts_cerebellum.csv")
coldata <- bl$read_csv("data/GSE96870_coldata_cerebellum.csv")
coldata$sex_time <- paste0(coldata$sex, "_", coldata$time)
names <- coldata$sample
counts <- counts_all[rowSums(counts_all[names]) > 5, c("gene", names)]
rownames(counts) <- NULL
cat(sprintf("genes %d samples %d\n", nrow(counts), length(names)))

# DESeq2 names the coefficients of a fit its own way (resultsNames): Intercept, a level as
# sex_Male_vs_Female, an interaction as sexMale.timeDay8.
deseq_names <- function(d, refs) {
  names(d) <- vapply(names(d), function(c) {
    factor <- Filter(function(v) startsWith(c, v) && !grepl(":", c, fixed = TRUE), names(refs))
    if (c == "(Intercept)") "Intercept"
    else if (grepl(":", c, fixed = TRUE)) gsub(":", ".", c, fixed = TRUE)
    else if (length(factor)) sprintf("%s_%s_vs_%s", factor[1], substring(c, nchar(factor[1]) + 1), refs[[factor[1]]])
    else c
  }, "", USE.NAMES = FALSE)
  d
}
refs <- list(sex = "Female", time = "Day0")
show <- function(name, r) cat(sprintf("%s: up %d down %d outliers %d low counts %d\n", name,
  as.integer(r$summary$up), as.integer(r$summary$down), as.integer(r$summary$outliers), as.integer(r$summary$low_mean)))
as_table <- function(m) as.data.frame(bl$to_table(m), check.names = FALSE)

# Fit sex and day.
# Day 8 against day 0 asked twice: by naming the levels, and by the weights of the coefficients.
d9 <- bl$model_matrix(coldata, "~ sex + time", list(rows = "sample"))
f9 <- fitted_of("fit_sex_time", coldata, deseq_names(as_table(d9), refs), c("sex", "time"))
fit <- bl$nb_fit(counts, d9)
res_time <- bl$nb_test(fit, list(factor = "time", level = "Day8", versus = "Day0"))
res_time_num <- bl$nb_test(fit, list(0, 0, 0, 1))
show("day 8 against day 0", res_time)
show("day 8 against day 0, by weights", res_time_num)

# Fit sex, day and their interaction.
# Day 8 against day 0 is now the change in the females; the interaction how much more or less
# it is in the males.
d10 <- bl$model_matrix(coldata, "~ sex * time", list(rows = "sample"))
f10 <- fitted_of("fit_sex_time_int", coldata, deseq_names(as_table(d10), refs), c("sex", "time"))
fit_int <- bl$nb_fit(counts, d10)
res_time_female <- bl$nb_test(fit_int, list(factor = "time", level = "Day8", versus = "Day0"))
res_time_int <- bl$nb_test(fit_int, "sexMale:timeDay8")

# Fit one factor of sex and day.
# Six groups, each with its own coefficient; the same two questions asked as differences of them.
d11 <- bl$model_matrix(coldata, "~ 0 + sex_time", list(rows = "sample"))
f11 <- fitted_of("fit_sex_time_single", coldata, as_table(d11), c("sex", "time"))
cat(sprintf("coefficients %s\n", paste(unlist(bl$colnames(d11)), collapse = " ")))
fit_single <- bl$nb_fit(counts, d11)
res_time_female_single <- bl$nb_test(fit_single, list(factor = "sex_time", level = "Female_Day8", versus = "Female_Day0"))
res_time_int_single <- bl$nb_test(fit_single, list(1, 0, -1, -1, 0, 1))
show("females, day 8 against day 0", res_time_female)
show("females, day 8 against day 0, one factor", res_time_female_single)
show("interaction", res_time_int)
show("interaction, one factor", res_time_int_single)

# Compare the answers.
# The same question asked of two designs gives the same p-values.
a <- as.data.frame(res_time$results)
b <- as.data.frame(res_time_num$results)
cat(sprintf("largest difference of log2fc, by name and by weights: %.2e\n", max(abs(a$log2fc - b$log2fc), na.rm = TRUE)))
cat(sprintf("largest difference of p, by name and by weights: %.2e\n", max(abs(a$pvalue - b$pvalue), na.rm = TRUE)))

# Save the results.
tested <- function(name, r) {
  t <- as.data.frame(r$results)
  found <- t[!is.na(t$padj) & t$padj < 0.1, ]
  data.frame(test = name, up = sum(found$log2fc > 0), down = sum(found$log2fc < 0))
}
write.csv(rbind(tested("day8_vs_day0", res_time), tested("day8_vs_day0_weights", res_time_num),
  tested("female_day8_vs_day0", res_time_female), tested("female_day8_vs_day0_single", res_time_female_single),
  tested("interaction_day8", res_time_int), tested("interaction_day8_single", res_time_int_single)), "tests.csv", row.names = FALSE)
write.csv(rbind(f1, f2, f3, f4, f5, f6, f7, f8, f9, f10, f11), "fitted.csv", row.names = FALSE)
write.csv(cooccurrence, "cooccurrence.csv", row.names = FALSE)
cat("saved tests.csv, fitted.csv and cooccurrence.csv\n")
