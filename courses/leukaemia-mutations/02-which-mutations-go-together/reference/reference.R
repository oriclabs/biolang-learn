# The lesson in R, written by us: maftools, and plots of ggplot2.
# Run from the lesson's folder, with data/ beside it.
suppressMessages({
  library(maftools)
  library(ggplot2)
})
draw <- function(plot, file, width = 4.8, height = 3.4) {
  svg(file, width = width, height = height)
  print(plot)
  invisible(dev.off())
}

# Are two genes changed together by chance?
laml <- read.maf("data/tcga_laml.maf.gz", clinicalData = NULL, verbose = FALSE)
top <- head(as.data.frame(getGeneSummary(laml))$Hugo_Symbol, 25)
pdf(NULL)
pairs <- as.data.frame(somaticInteractions(laml, top = 25, pvalue = c(0.05, 0.1), returnAll = TRUE))
invisible(dev.off())
pairs$pair <- mapply(function(a, b) paste(sort(c(a, b), method = "radix"), collapse = " + "), as.character(pairs$gene1), as.character(pairs$gene2))
print(pairs[pairs$pair == "ASXL1 + RUNX1", ])

# What about all pairs of 25 genes?
pairs$p_adjusted <- p.adjust(pairs$pValue, "BH")
pairs$tends <- ifelse(pairs$oddsRatio > 1, "together", "apart")
below <- pairs[pairs$pValue < 0.05, ]
below <- with(below, data.frame(pair, both = `11`, one = `01` + `10`, neither = `00`, odds_ratio = oddsRatio, p = pValue, p_adjusted, tends))
print(below)
write.csv(below, "pairs.csv", row.names = FALSE)
at <- match(as.character(pairs$gene1), top) > match(as.character(pairs$gene2), top)
tiles <- data.frame(first = ifelse(at, as.character(pairs$gene2), as.character(pairs$gene1)), second = ifelse(at, as.character(pairs$gene1), as.character(pairs$gene2)), strength = ifelse(pairs$oddsRatio > 1, 1, -1) * pmin(4, -log10(pairs$pValue)))
draw(ggplot(tiles, aes(factor(first, top), factor(second, rev(top)), fill = strength)) + geom_tile() + scale_fill_gradient2("-log10 p", low = "#2a78d6", high = "#e34948") +
  labs(x = NULL, y = NULL) + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)), "pairs.svg", 6.2, 5.2)

# Do the changes hit the same place of the protein?
placed <- as.data.frame(laml@data)
found <- regmatches(placed$Protein_Change, regexpr("[0-9]+", placed$Protein_Change))
placed <- placed[grepl("[0-9]", placed$Protein_Change), ]
spots <- as.data.frame(table(spot = paste(placed$Hugo_Symbol, found)), responseName = "variants")
hot <- spots[spots$variants >= 5, ]
hot <- hot[order(-hot$variants, hot$spot), ]
print(hot)
write.csv(hot, "spots.csv", row.names = FALSE)
svg("dnmt3a.svg", width = 7, height = 3.4)
suppressWarnings(lollipopPlot(laml, gene = "DNMT3A", AACol = "Protein_Change", labelPos = 882))
invisible(dev.off())

# Why do the odds ratios differ a little?
# fisher.test() ends its search early; with a finer one it finds what BioLang finds.
exact <- function(a, b, c, d) uniroot(function(t) {
  k <- 0:min(a + b, a + c)
  w <- exp(lchoose(a + c, k) + lchoose(b + d, a + b - k) + k * log(t))
  sum(k * w) / sum(w) - a
}, c(1e-3, 1e4), tol = 1e-12)$root
print(c(exact(4, 1, 12, 176), pairs$oddsRatio[pairs$pair == "ASXL1 + RUNX1"]), digits = 10)

# Are these the numbers of the maftools guide?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
