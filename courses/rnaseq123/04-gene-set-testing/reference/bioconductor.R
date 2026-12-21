# The RNAseq123 workflow's "Gene set testing with camera", in its own code (RNAseq123 1.34.0,
# Artistic-2.0): the counts are read, filtered, normalised and fitted as in the lessons before,
# from data/; the gene sets are read from the package's mouse_c2_v5p1.rda in data/, the barcode
# plot is saved at the workflow's size, and the tables the other programs write are written at
# the end.
suppressMessages({
  library(limma)
  library(edgeR)
  library(Mus.musculus)
})
options(digits = 3, width = 90)
drawn <- function(file, draw, width = 8, height = 4) {
  if (endsWith(file, ".png")) png(file, width = width, height = height, units = "in", res = 100) else svg(file, width = width, height = height)
  draw()
  invisible(dev.off())
}

# Read, filter and normalise the counts, and fit the model.
# As in the lessons before.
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

design <- model.matrix(~0 + group + lane)
colnames(design) <- gsub("group", "", colnames(design))
contr.matrix <- makeContrasts(
   BasalvsLP = Basal - LP,
   BasalvsML = Basal - ML,
   LPvsML = LP - ML,
   levels = colnames(design))
v <- voom(x, design)
vfit <- lmFit(v, design)
vfit <- contrasts.fit(vfit, contrasts = contr.matrix)
efit <- eBayes(vfit)

# Read the gene sets.
# The workflow loads them from its own package; here the same file is read from data/.
load("data/mouse_c2_v5p1.rda")
cat(sprintf("gene sets: %d\n", length(Mm.c2)))
idx <- ids2indices(Mm.c2, id = rownames(v))
cat(sprintf("gene sets with a gene of the data: %d\n", length(idx)))

# Test each gene set with camera.
cam.BasalvsLP <- camera(v, idx, design, contrast = contr.matrix[, 1])
head(cam.BasalvsLP, 5)
cam.BasalvsML <- camera(v, idx, design, contrast = contr.matrix[, 2])
head(cam.BasalvsML, 5)
cam.LPvsML <- camera(v, idx, design, contrast = contr.matrix[, 3])
head(cam.LPvsML, 5)

# Draw a barcode plot.
drawn("barcode.svg", function() barcodeplot(efit$t[, 3], index = idx$LIM_MAMMARY_LUMINAL_MATURE_UP,
                                            index2 = idx$LIM_MAMMARY_LUMINAL_MATURE_DN, main = "LPvsML"), 6, 6)

# Save the results.
saved <- function(cam, file) {
  write.csv(data.frame(term = rownames(cam), size = cam$NGenes, direction = cam$Direction,
                       p_value = cam$PValue, fdr = cam$FDR), file, row.names = FALSE)
}
saved(cam.BasalvsLP, "camera_basal_vs_lp.csv")
saved(cam.BasalvsML, "camera_basal_vs_ml.csv")
saved(cam.LPvsML, "camera_lp_vs_ml.csv")
