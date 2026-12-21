# The course's own code, episode "Extra exploration of design matrices" (06-extra-design.Rmd),
# chunk by chunk. Changes: print() shows what the course's console shows; each plot is saved as
# an SVG of 7 by 7 inches (a list of plots one file each); the course reads a saved
# SummarizedExperiment, here it is built from the same three files as in "Importing and
# annotating"; the numbers the other programs print are printed at the end; sessionInfo() is
# left out.
suppressPackageStartupMessages({
    library(SummarizedExperiment)
    library(ExploreModelMatrix)
    library(dplyr)
    library(DESeq2)
})
save_plot <- function(p, file) { svg(file, width = 7, height = 7); print(p); invisible(dev.off()) }
save_list <- function(ps, stem) for (i in seq_along(ps)) save_plot(ps[[i]], sprintf("%s_%d.svg", stem, i))
# What each group's fitted value is made of, read from ExploreModelMatrix's own plots: one row
# per group, keyed by its variables in alphabetical order (the plot's title holds the one it is
# split by).
fitted_rows <- list()
keep_fitted <- function(vd, name) {
  for (p in vd$plotlist) {
    d <- as.data.frame(p$data)
    vars <- setdiff(names(d), c("groupby", "value", "nSamples", "vjust", "colorby"))
    split <- if (nzchar(d$groupby[1])) strsplit(d$groupby[1], " = ")[[1]] else NULL
    key <- function(i) {
      kv <- setNames(as.character(unlist(d[i, vars])), vars)
      if (!is.null(split)) kv[split[1]] <- split[2]
      kv <- kv[order(names(kv), method = "radix")]
      paste0(name, ": ", paste(names(kv), kv, sep = "=", collapse = ", "))
    }
    keys <- vapply(seq_len(nrow(d)), key, "")
    for (k in unique(keys)) {
      rows <- d[keys == k, ]
      fitted_rows[[length(fitted_rows) + 1]] <<- data.frame(key = k, fitted = paste(trimws(rows$value), collapse = " "),
                                                            samples = rows$nSamples[1])
    }
  }
}
# Read the sample table.
meta <- read.csv("data/GSE96870_coldata_all.csv", row.names = 1)
print(head(meta))
print(table(meta$time, meta$infection))
print(table(meta$age))
vd <- VisualizeDesign(sampleData = meta,
                      designFormula = ~ tissue + time + sex)
save_list(vd$cooccurrenceplots, "cooccurrence")
cooc <- do.call(rbind, lapply(vd$cooccurrenceplots, function(p) {
  d <- as.data.frame(p$data)
  data.frame(combination = sprintf("sex=%s, time=%s, tissue=%s", d$sex, d$time, sub("tissue = ", "", d$groupby)), samples = d$nSamples)
}))
# Compare males and females.
meta_noninf_spc <- meta %>% filter(time == "Day0" &
                                       tissue == "Spinalcord")
print(meta_noninf_spc)
vd <- VisualizeDesign(sampleData = meta_noninf_spc,
                      designFormula = ~ sex)
print(vd$designmatrix)
save_list(vd$plotlist, "design_sex")
keep_fitted(vd, "sex")
print(model.matrix(~ sex, data = meta_noninf_spc))
# Leave out the intercept.
vd <- VisualizeDesign(sampleData = meta_noninf_spc,
                      designFormula = ~ 0 + sex)
print(vd$designmatrix)
save_list(vd$plotlist, "design_sex_noint")
keep_fitted(vd, "sex_noint")
# Compare the days.
meta_male_spc <- meta %>% filter(sex == "Male" & tissue == "Spinalcord")
print(meta_male_spc)
vd <- VisualizeDesign(sampleData = meta_male_spc, designFormula = ~ time)
print(vd$designmatrix)
save_list(vd$plotlist, "design_time")
keep_fitted(vd, "time")
# Two factors.
meta_noninf <- meta %>% filter(time == "Day0")
print(meta_noninf)
vd <- VisualizeDesign(sampleData = meta_noninf,
                      designFormula = ~ sex + tissue)
print(vd$designmatrix)
save_list(vd$plotlist, "design_sex_tissue")
keep_fitted(vd, "sex_tissue")
# Two factors and their interaction.
vd <- VisualizeDesign(sampleData = meta_noninf,
                      designFormula = ~ sex * tissue)
print(vd$designmatrix)
save_list(vd$plotlist, "design_sex_tissue_int")
keep_fitted(vd, "sex_tissue_int")
# One factor of the combinations.
meta_noninf$sex_tissue <- paste0(meta_noninf$sex, "_", meta_noninf$tissue)
print(meta_noninf)
vd <- VisualizeDesign(sampleData = meta_noninf,
                      designFormula = ~ 0 + sex_tissue)
print(vd$designmatrix)
save_list(vd$plotlist, "design_sex_tissue_combined")
keep_fitted(vd, "sex_tissue_combined")
# Paired samples.
meta_fem_day0 <- meta %>% filter(sex == "Female" &
                                     time == "Day0")
meta_fem_day0$mouse <- factor(meta_fem_day0$mouse)
print(meta_fem_day0)
vd <- VisualizeDesign(sampleData = meta_fem_day0,
                      designFormula = ~ mouse + tissue)
print(vd$designmatrix)
save_list(vd$plotlist, "design_paired")
keep_fitted(vd, "paired")
# Compare within and between mice.
meta_fem_day04 <- meta %>%
    filter(sex == "Female" &
               time %in% c("Day0", "Day4")) %>%
    droplevels()
meta_fem_day04$mouse <- factor(meta_fem_day04$mouse)
print(meta_fem_day04)
design <- model.matrix(~ mouse, data = meta_fem_day04)
design <- cbind(design,
                Spc.Day0 = meta_fem_day04$tissue == "Spinalcord" &
                    meta_fem_day04$time == "Day0",
                Spc.Day4 = meta_fem_day04$tissue == "Spinalcord" &
                    meta_fem_day04$time == "Day4")
rownames(design) <- rownames(meta_fem_day04)
print(design)
vd <- VisualizeDesign(sampleData = meta_fem_day04 %>%
                          select(time, tissue, mouse),
                      designFormula = NULL,
                      designMatrix = design, flipCoordFitted = FALSE)
print(vd$designmatrix)
save_list(vd$plotlist, "design_within_between")
keep_fitted(vd, "within_between")
# Read the counts.
counts <- read.csv("data/GSE96870_counts_cerebellum.csv", row.names = 1)
coldata <- read.csv("data/GSE96870_coldata_cerebellum.csv", row.names = 1)
rowranges <- read.delim("data/GSE96870_rowranges.tsv", sep = "\t", colClasses = c(ENTREZID = "character"),
                        header = TRUE, quote = "", row.names = 5)
se0 <- SummarizedExperiment(assays = list(counts = as.matrix(counts)),
                            rowRanges = as(rowranges, "GRanges"), colData = coldata)
# Fit sex and day.
se <- se0[rowSums(assay(se0, "counts")) > 5, ]
dds <- DESeq2::DESeqDataSet(se, design = ~ sex + time)
dds <- DESeq(dds, quiet = TRUE)
print(attr(dds, "modelMatrix"))
print(resultsNames(dds))
vd <- VisualizeDesign(sampleData = colData(dds)[, c("sex", "time")],
                      designMatrix = attr(dds, "modelMatrix"),
                      flipCoordFitted = TRUE)
save_list(vd$plotlist, "design_fit_sex_time")
keep_fitted(vd, "fit_sex_time")
resTime <- results(dds, contrast = c("time", "Day8", "Day0"))
resTimeNum <- results(dds, contrast = c(0, 0, 0, 1))
summary(resTime)
summary(resTimeNum)
png("compare_lfc.png", width = 7, height = 7, units = "in", res = 100)
plot(resTime$log2FoldChange, resTimeNum$log2FoldChange)
abline(0, 1)
invisible(dev.off())
png("compare_p.png", width = 7, height = 7, units = "in", res = 100)
plot(-log10(resTime$pvalue), -log10(resTimeNum$pvalue))
abline(0, 1)
invisible(dev.off())
# Fit sex, day and their interaction.
dds <- DESeq2::DESeqDataSet(se, design = ~ sex * time)
dds <- DESeq(dds, quiet = TRUE)
print(attr(dds, "modelMatrix"))
vd <- VisualizeDesign(sampleData = colData(dds)[, c("sex", "time")],
                      designMatrix = attr(dds, "modelMatrix"),
                      flipCoordFitted = TRUE)
save_list(vd$plotlist, "design_fit_sex_time_int")
keep_fitted(vd, "fit_sex_time_int")
resTimeFemale <- results(dds, contrast = c("time", "Day8", "Day0"))
resTimeInt <- results(dds, name = "sexMale.timeDay8")
# Fit one factor of sex and day.
se$sex_time <- paste0(se$sex, "_", se$time)
dds <- DESeq2::DESeqDataSet(se, design = ~ 0 + sex_time)
dds <- DESeq(dds, quiet = TRUE)
print(attr(dds, "modelMatrix"))
vd <- VisualizeDesign(sampleData = colData(dds)[, c("sex", "time")],
                      designMatrix = attr(dds, "modelMatrix"),
                      flipCoordFitted = TRUE)
save_list(vd$plotlist, "design_fit_sex_time_single")
keep_fitted(vd, "fit_sex_time_single")
resTimeFemaleSingle <- results(dds, contrast = c("sex_time", "Female_Day8", "Female_Day0"))
print(resultsNames(dds))
resTimeIntSingle <- results(dds, contrast = c(1, 0, -1, -1, 0, 1))
# Compare the answers.
summary(resTimeFemale)
summary(resTimeFemaleSingle)
png("compare_female.png", width = 7, height = 7, units = "in", res = 100)
plot(-log10(resTimeFemale$pvalue), -log10(resTimeFemaleSingle$pvalue))
abline(0, 1)
invisible(dev.off())
summary(resTimeInt)
summary(resTimeIntSingle)
png("compare_interaction.png", width = 7, height = 7, units = "in", res = 100)
plot(-log10(resTimeInt$pvalue), -log10(resTimeIntSingle$pvalue))
abline(0, 1)
invisible(dev.off())
# Save the results.
tab <- function(r, name) { s <- r[!is.na(r$padj) & r$padj < 0.1, ]; data.frame(test = name, up = sum(s$log2FoldChange > 0), down = sum(s$log2FoldChange < 0)) }
write.csv(rbind(tab(resTime, "day8_vs_day0"), tab(resTimeNum, "day8_vs_day0_weights"), tab(resTimeFemale, "female_day8_vs_day0"),
  tab(resTimeFemaleSingle, "female_day8_vs_day0_single"), tab(resTimeInt, "interaction_day8"), tab(resTimeIntSingle, "interaction_day8_single")),
  "tests.csv", row.names = FALSE)
write.csv(do.call(rbind, fitted_rows), "fitted.csv", row.names = FALSE)
write.csv(cooc, "cooccurrence.csv", row.names = FALSE)
