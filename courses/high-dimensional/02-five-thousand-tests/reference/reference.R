# The lesson in R, written by us: limma, as in the course, and plots of ggplot2.
# Run from the lesson's folder, with data/ beside it.
suppressPackageStartupMessages(library(SummarizedExperiment))
suppressPackageStartupMessages(library(limma))
suppressPackageStartupMessages(library(ggplot2))

draw <- function(plot, file, width = 4.8, height = 3.4) {
  if (endsWith(file, ".png")) png(file, width = width, height = height, units = "in", res = 200) else svg(file, width = width, height = height)
  print(plot)
  invisible(dev.off())
}

# Does one site change with age?
study <- readRDS("data/methylation.rds")
sites <- assay(study)
samples <- as.data.frame(colData(study))
age <- samples$Age
one <- lm(sites[1, ] ~ age)
print(coef(summary(one)))
draw(ggplot(data.frame(age, level = sites[1, ]), aes(age, level)) + geom_point() + geom_abline(intercept = coef(one)[1], slope = coef(one)[2]), "site.svg")

# What about all sites?
test_all <- function(values) topTable(eBayes(lmFit(sites, model.matrix(~ values))), coef = 2, number = Inf)
by_age <- test_all(age)
print(head(by_age))
top <- head(by_age, 20)
write.csv(data.frame(site = rownames(top), log2fc = top$logFC, mean = top$AveExpr, stat = top$t, pvalue = top$P.Value, padj = top$adj.P.Val), "top.csv", row.names = FALSE)
volcano <- function(results, file) draw(ggplot(results, aes(logFC, -log10(P.Value))) + geom_point(alpha = 0.4) + geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "#e34948") +
  labs(x = "change for each unit", y = "-log10 p"), file)
volcano(by_age, "age.png")

# Do smokers differ?
smokes <- as.integer(samples$smoker == "Yes")
by_smoking <- test_all(smokes)
volcano(by_smoking, "smoking.png")

# What does chance alone give?
by_chance <- test_all(age[(seq_along(age) + 10) %% 37 + 1])
volcano(by_chance, "chance.png")

# Which p-values can we believe?
found <- do.call(rbind, Map(function(tested, r) data.frame(tested, raw = sum(r$P.Value < 0.05), bonferroni = sum(p.adjust(r$P.Value, "bonferroni") < 0.05), bh = sum(p.adjust(r$P.Value, "BH") < 0.05)),
  c("age", "smoking", "shuffled age"), list(by_age, by_smoking, by_chance)))
print(found, row.names = FALSE)
write.csv(found, "found.csv", row.names = FALSE)
raw <- by_age$P.Value
adjusted <- rbind(data.frame(p = raw, adjusted = p.adjust(raw, "bonferroni"), method = "Bonferroni"), data.frame(p = raw, adjusted = p.adjust(raw, "BH"), method = "Benjamini-Hochberg"))
draw(ggplot(adjusted, aes(p, adjusted, colour = method)) + geom_line() + geom_hline(yintercept = 0.05, linetype = "dashed") + scale_x_log10() + scale_y_log10() +
  scale_colour_manual(values = c(Bonferroni = "#2a78d6", `Benjamini-Hochberg` = "#e34948")) + labs(x = "p-value", y = "adjusted p-value"), "adjusted.svg", 6)

# Could it be the kind of cell?
# The kind of cell in each sample, from the record of the data at GEO, GSE110554.
kinds <- strsplit("Neu NK Neu Bcell NK NK CD4T Bcell Neu CD8T CD8T Mono CD4T CD4T Mono CD8T Neu Mono CD8T Mono CD8T Bcell Mono CD8T CD4T Bcell CD4T Neu Bcell NK Mono NK Bcell CD4T Neu CD4T NK", " ")[[1]]
of_kind <- data.frame(kind = sort(unique(kinds)), samples = as.vector(table(kinds)), age = as.vector(tapply(age, kinds, mean)))
print(of_kind, row.names = FALSE)
write.csv(of_kind, "kinds.csv", row.names = FALSE)
differ <- apply(sites, 1, function(level) anova(lm(level ~ kinds))[1, "Pr(>F)"])
same_kind <- topTable(eBayes(lmFit(sites, model.matrix(~ age + kinds))), coef = 2, number = Inf)$P.Value
count <- function(p) data.frame(raw = sum(p < 0.05), bonferroni = sum(p.adjust(p, "bonferroni") < 0.05), bh = sum(p.adjust(p, "BH") < 0.05))
compared <- data.frame(tested = c("kind of cell", "age, within a kind"), rbind(count(differ), count(same_kind)))
print(compared, row.names = FALSE)
write.csv(compared, "compared.csv", row.names = FALSE)

# Are these the numbers of the course?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
