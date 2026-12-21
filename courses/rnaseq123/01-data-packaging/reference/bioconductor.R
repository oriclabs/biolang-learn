# The RNAseq123 workflow's "Data packaging", in its own code (RNAseq123 1.34.0, Artistic-2.0):
# the files are read from data/, where the lesson keeps them, and gunzipped into this folder as
# the workflow does; the tables the other programs write are written at the end.
suppressMessages({
  library(limma)
  library(edgeR)
  library(Mus.musculus)
})
options(digits = 3, width = 90)

# Read in the count data.
files <- c("GSM1545535_10_6_5_11.txt", "GSM1545536_9_6_5_11.txt",
   "GSM1545538_purep53.txt", "GSM1545539_JMS8-2.txt",
   "GSM1545540_JMS8-3.txt", "GSM1545541_JMS8-4.txt",
   "GSM1545542_JMS8-5.txt", "GSM1545544_JMS9-P7c.txt",
   "GSM1545545_JMS9-P8c.txt")
for (i in files)
  R.utils::gunzip(file.path("data", paste(i, ".gz", sep = "")), destname = i, overwrite = TRUE, remove = FALSE)
read.delim(files[1], nrow = 5)
x <- readDGE(files, columns = c(1, 3))
class(x)
dim(x)

# Organise the sample information.
samplenames <- substring(colnames(x), 12, nchar(colnames(x)))
samplenames
colnames(x) <- samplenames
group <- as.factor(c("LP", "ML", "Basal", "Basal", "ML", "LP",
                     "Basal", "ML", "LP"))
x$samples$group <- group
lane <- as.factor(rep(c("L004", "L006", "L008"), c(3, 4, 2)))
x$samples$lane <- lane
x$samples

# Organise the gene annotations.
geneid <- rownames(x)
genes <- select(Mus.musculus, keys = geneid, columns = c("SYMBOL", "TXCHROM"),
                keytype = "ENTREZID")
head(genes)
cat(sprintf("annotation rows: %d, on more than one chromosome: %d\n", nrow(genes),
            length(unique(genes$ENTREZID[duplicated(genes$ENTREZID)]))))

# Keep the first chromosome of each gene.
genes <- genes[!duplicated(genes$ENTREZID), ]
x$genes <- genes
x
cat(sprintf("annotated genes: %d, without a symbol: %d\n", nrow(genes), sum(is.na(genes$SYMBOL))))

# Save the results.
write.csv(data.frame(sample = colnames(x), group = x$samples$group, lane = x$samples$lane,
                     lib_size = x$samples$lib.size), "samples.csv", row.names = FALSE)
write.csv(data.frame(gene = genes$ENTREZID, symbol = genes$SYMBOL, chromosome = genes$TXCHROM),
          "genes.csv", row.names = FALSE, na = "")
write.csv(data.frame(gene = rownames(x), x$counts, check.names = FALSE), "counts.csv", row.names = FALSE)
