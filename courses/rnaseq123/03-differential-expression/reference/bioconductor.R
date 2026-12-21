# The RNAseq123 workflow's "Differential expression analysis", in its own code (RNAseq123
# 1.34.0, Artistic-2.0): the counts are read, filtered and normalised as in the lessons before,
# from data/; the figures are saved at the workflow's sizes (the MD plot, which the workflow
# draws without showing, too), and the tables the other programs write are written at the end.
# Glimma's interactive MD page is written as the workflow writes it.
suppressMessages({
  library(limma)
  library(Glimma)
  library(edgeR)
  library(Mus.musculus)
  library(gplots)
})
options(digits = 3, width = 90)
drawn <- function(file, draw, width = 8, height = 4) {
  if (endsWith(file, ".png")) png(file, width = width, height = height, units = "in", res = 100) else svg(file, width = width, height = height)
  draw()
  invisible(dev.off())
}

# Read, filter and normalise the counts.
# As in "Data packaging" and "Data pre-processing".
files <- c("GSM1545535_10_6_5_11.txt", "GSM1545536_9_6_5_11.txt",
   "GSM1545538_purep53.txt", "GSM1545539_JMS8-2.txt",
   "GSM1545540_JMS8-3.txt", "GSM1545541_JMS8-4.txt",
   "GSM1545542_JMS8-5.txt", "GSM1545544_JMS9-P7c.txt",
   "GSM1545545_JMS9-P8c.txt")
for (i in files)
  R.utils::gunzip(file.path("data", paste(i, ".gz", sep = "")), destname = i, overwrite = TRUE, remove = FALSE)
x <- readDGE(files, columns = c(1, 3))
samplenames <- substring(colnames(x), 12, nchar(colnames(x)))
colnames(x) <- samplenames
group <- as.factor(c("LP", "ML", "Basal", "Basal", "ML", "LP",
                     "Basal", "ML", "LP"))
x$samples$group <- group
lane <- as.factor(rep(c("L004", "L006", "L008"), c(3, 4, 2)))
x$samples$lane <- lane
geneid <- rownames(x)
genes <- suppressMessages(select(Mus.musculus, keys = geneid, columns = c("SYMBOL", "TXCHROM"),
                                 keytype = "ENTREZID"))
genes <- genes[!duplicated(genes$ENTREZID), ]
x$genes <- genes
keep.exprs <- filterByExpr(x, group = group)
x <- x[keep.exprs, , keep.lib.sizes = FALSE]
x <- calcNormFactors(x, method = "TMM")
lcpm <- cpm(x, log = TRUE)
cat(sprintf("genes: %d\n", nrow(x)))

# Creating a design matrix and contrasts.
design <- model.matrix(~0 + group + lane)
colnames(design) <- gsub("group", "", colnames(design))
design
contr.matrix <- makeContrasts(
   BasalvsLP = Basal - LP,
   BasalvsML = Basal - ML,
   LPvsML = LP - ML,
   levels = colnames(design))
contr.matrix

# Removing heteroscedascity from count data.
v <- NULL
efit <- NULL
vfit <- NULL
drawn("voom.png", function() {
  par(mfrow = c(1, 2))
  v <<- voom(x, design, plot = TRUE)
  vfit <<- lmFit(v, design)
  vfit <<- contrasts.fit(vfit, contrasts = contr.matrix)
  efit <<- eBayes(vfit)
  plotSA(efit, main = "Final model: Mean-variance trend")
})
v
cat(sprintf("prior variance %.4f on %.2f degrees of freedom\n", efit$s2.prior, efit$df.prior))

# Examining the number of DE genes.
summary(decideTests(efit))
tfit <- treat(vfit, lfc = 1)
dt <- decideTests(tfit)
summary(dt)
de.common <- which(dt[, 1] != 0 & dt[, 2] != 0)
cat(sprintf("DE in both basal comparisons: %d\n", length(de.common)))
head(tfit$genes$SYMBOL[de.common], n = 20)
drawn("venn.svg", function() vennDiagram(dt[, 1:2], circle.col = c("turquoise", "salmon")), 6, 6)
write.fit(tfit, dt, file = "results.txt")

# Examining individual DE genes from top to bottom.
basal.vs.lp <- topTreat(tfit, coef = 1, n = Inf)
basal.vs.ml <- topTreat(tfit, coef = 2, n = Inf)
head(basal.vs.lp)
head(basal.vs.ml)

# Useful graphical representations of differential expression results.
drawn("md.png", function() plotMD(tfit, column = 1, status = dt[, 1], main = colnames(tfit)[1],
                                   xlim = c(-8, 13)), 7, 7)
glMDPlot(tfit, coef = 1, status = dt, main = colnames(tfit)[1],
         side.main = "ENTREZID", counts = lcpm, groups = group, launch = FALSE)

# Draw a heatmap of the top genes.
basal.vs.lp.topgenes <- basal.vs.lp$ENTREZID[1:100]
i <- which(v$genes$ENTREZID %in% basal.vs.lp.topgenes)
mycol <- colorpanel(1000, "blue", "white", "red")
drawn("heatmap.svg", function() heatmap.2(lcpm[i, ], scale = "row",
   labRow = v$genes$SYMBOL[i], labCol = group,
   col = mycol, trace = "none", density.info = "none",
   margin = c(8, 6), lhei = c(2, 10), dendrogram = "column"), 5, 8)

# Save the results.
tests <- function(fit, name) {
  data.frame(gene = rownames(fit), symbol = fit$genes$SYMBOL,
             logFC = fit$coefficients[, name], t = fit$t[, name], p_value = fit$p.value[, name])
}
write.csv(data.frame(gene = rownames(v), mean = efit$Amean, sigma = efit$sigma), "genes.csv",
          row.names = FALSE, na = "")
write.csv(cbind(tests(efit, "BasalvsLP"), adj_p_value = p.adjust(efit$p.value[, "BasalvsLP"], "BH")),
          "basal_vs_lp.csv", row.names = FALSE, na = "")
write.csv(cbind(tests(tfit, "BasalvsLP"), adj_p_value = p.adjust(tfit$p.value[, "BasalvsLP"], "BH"),
                status = as.vector(dt[, "BasalvsLP"])), "treat_basal_vs_lp.csv", row.names = FALSE, na = "")
write.csv(cbind(tests(tfit, "BasalvsML"), adj_p_value = p.adjust(tfit$p.value[, "BasalvsML"], "BH"),
                status = as.vector(dt[, "BasalvsML"])), "treat_basal_vs_ml.csv", row.names = FALSE, na = "")
write.csv(cbind(tests(tfit, "LPvsML"), adj_p_value = p.adjust(tfit$p.value[, "LPvsML"], "BH"),
                status = as.vector(dt[, "LPvsML"])), "treat_lp_vs_ml.csv", row.names = FALSE, na = "")
write.csv(data.frame(gene = basal.vs.lp$ENTREZID[1:100], rank = 1:100), "top100.csv", row.names = FALSE)
