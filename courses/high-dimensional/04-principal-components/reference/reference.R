# The lesson in R, written by us: R's prcomp, as in the course, and plots of ggplot2.
# Run from the lesson's folder, with data/ beside it.
suppressPackageStartupMessages(library(SummarizedExperiment))
suppressPackageStartupMessages(library(ggplot2))

draw <- function(plot, file, width = 4.8, height = 3.4) {
  svg(file, width = width, height = height)
  print(plot)
  invisible(dev.off())
}

# Why do the units matter?
patients <- readRDS("data/prostate.rds")[c("lcavol", "lweight", "lbph", "lcp", "lpsa")]
spreads <- data.frame(variable = names(patients), variance = sapply(patients, var))
print(spreads, row.names = FALSE)
write.csv(spreads, "spreads.csv", row.names = FALSE)

# How much does each component explain?
small <- prcomp(patients, scale. = TRUE)
parts <- data.frame(component = paste0("PC", 1:5), variance = small$sdev^2, percent = 100 * small$sdev^2 / sum(small$sdev^2))
print(parts, row.names = FALSE)
write.csv(parts, "components.csv", row.names = FALSE)
draw(ggplot(parts, aes(component, percent)) + geom_col(fill = "#9ec5f4") + geom_line(aes(group = 1)) + geom_point() + labs(x = NULL, y = "percent of the variance"), "scree.svg")

# What are the components made of?
turn <- function(p) {
  signs <- apply(p$rotation, 2, function(v) sign(v[which.max(abs(v))]))
  p$rotation <- sweep(p$rotation, 2, signs, "*")
  p$x <- sweep(p$x, 2, signs, "*")
  p
}
small <- turn(small)
print(small$rotation)
write.csv(data.frame(variable = rownames(small$rotation), small$rotation), "loadings.csv", row.names = FALSE)
arrows <- data.frame(4 * small$rotation, name = rownames(small$rotation))
draw(ggplot(small$x, aes(PC1, PC2)) + geom_point(colour = "#999999") + geom_segment(data = arrows, aes(x = 0, y = 0, xend = PC1, yend = PC2), arrow = arrow(length = unit(0.1, "inches")), colour = "#e34948") +
  geom_text(data = arrows, aes(PC1 * 4.5 / 4, PC2 * 4.5 / 4, label = name), colour = "#e34948"), "patients.svg", 4.8, 4)

# What about thousands of genes?
study <- readRDS("data/cancer_expression.rds")
genes <- assay(study)
women <- as.data.frame(colData(study))
print(dim(genes))
spread <- apply(genes, 1, var)
used <- genes[-order(spread)[seq_len(floor(0.2 * nrow(genes)))], ]
big <- turn(prcomp(t(used)))
shares <- data.frame(component = 1:20, percent = (100 * big$sdev^2 / sum(big$sdev^2))[1:20])
print(shares)
write.csv(shares, "genes.csv", row.names = FALSE)
draw(ggplot(shares, aes(component, percent)) + geom_col(fill = "#9ec5f4") + geom_line() + geom_point() + labs(y = "percent of the variance"), "scree-genes.svg")

# Do the components know the disease?
map_of <- data.frame(big$x[, 1:2], grade = ifelse(is.na(women$Grade), "unknown", as.character(women$Grade)), receptor = ifelse(women$ER == "ER+", "yes", "no"))
draw(ggplot(map_of, aes(PC1, PC2, colour = grade)) + geom_point() + scale_colour_manual("Grade", values = c("#2a78d6", "#1baf7a", "#e34948")), "grade.svg", 5.6, 4)
draw(ggplot(map_of, aes(PC1, PC2, colour = receptor)) + geom_point() + scale_colour_manual("Receptor", values = c("#e34948", "#2a78d6")), "receptor.svg", 5.6, 4)
means <- data.frame(receptor = c("no", "yes"), women = as.vector(table(map_of$receptor)), PC1 = as.vector(tapply(map_of$PC1, map_of$receptor, mean)), PC2 = as.vector(tapply(map_of$PC2, map_of$receptor, mean)))
print(means, row.names = FALSE)
write.csv(means, "receptor.csv", row.names = FALSE)

# Which genes make the first component?
first <- big$rotation[, 1]
strong <- head(first[order(-abs(first))], 10)
print(strong)
write.csv(data.frame(gene = names(strong), loading = strong), "strong.csv", row.names = FALSE)

# Are these the numbers of the course?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
