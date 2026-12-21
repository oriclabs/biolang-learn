# The course's own code, episode "Importing and annotating quantified data into R"
# (03-import-annotate.Rmd), chunk by chunk. Changes: print() shows what the course's console
# shows; the two chunks that fail on purpose are wrapped in tryCatch() so the script goes on;
# saveRDS/readRDS write to the working folder; the two summary tables are written; sessionInfo()
# is left out.
suppressPackageStartupMessages({
    library(AnnotationDbi)
    library(org.Mm.eg.db)
    library(hgu95av2.db)
    library(SummarizedExperiment)
})
# Read the counts.
counts <- read.csv("data/GSE96870_counts_cerebellum.csv",
                   row.names = 1)
print(dim(counts))
# Read the sample information.
coldata <- read.csv("data/GSE96870_coldata_cerebellum.csv",
                    row.names = 1)
print(dim(coldata))
# Read the gene information.
rowranges <- read.delim("data/GSE96870_rowranges.tsv",
                        sep = "\t",
                        colClasses = c(ENTREZID = "character"),
                        header = TRUE,
                        quote = "",
                        row.names = 5)
print(dim(rowranges))
print(table(rowranges$gbkey))
# Check that the names match.
print(all.equal(colnames(counts), rownames(coldata))) # samples
print(all.equal(rownames(counts), rownames(rowranges))) # genes
tempindex <- match(colnames(counts), rownames(coldata))
coldata <- coldata[tempindex, ]
print(all.equal(colnames(counts), rownames(coldata)))
# Put them together.
stopifnot(rownames(rowranges) == rownames(counts), # features
          rownames(coldata) == colnames(counts)) # samples
se <- SummarizedExperiment(
    assays = list(counts = as.matrix(counts)),
    rowRanges = as(rowranges, "GRanges"),
    colData = coldata
)
print(tryCatch(SummarizedExperiment(
    assays = list(counts = as.matrix(counts)),
    rowRanges = as(rowranges, "GRanges"),
    colData = coldata[1:3,]
), error = function(e) conditionMessage(e)))
print(tryCatch(SummarizedExperiment(
  assays = list(counts = as.matrix(counts)),
  rowRanges = as(rowranges[c(2:nrow(rowranges), 1),], "GRanges"),
  colData = coldata
), error = function(e) conditionMessage(e)))
# Look inside.
print(head(assay(se)))
print(dim(assay(se)))
print(head(assay(se, "counts")))
print(colData(se))
print(dim(colData(se)))
print(head(rowData(se)))
print(dim(rowData(se)))
se$Label <- paste(se$sex, se$time, se$mouse, sep = "_")
print(se$Label)
colnames(se) <- se$Label
se$Group <- paste(se$sex, se$time, sep = "_")
print(se$Group)
se$Group <- factor(se$Group, levels = c("Female_Day0","Male_Day0",
                                        "Female_Day4","Male_Day4",
                                        "Female_Day8","Male_Day8"))
se <- se[, order(se$Group)]
print(colData(se))
se$Label <- factor(se$Label, levels = se$Label)
# Answer the course's questions.
print(table(se$infection))
se_infected <- se[, se$infection == "InfluenzaA"]
se_noninfected <- se[, se$infection == "NonInfected"]
means_infected <- rowMeans(assay(se_infected)[1:500, ])
means_noninfected <- rowMeans(assay(se_noninfected)[1:500, ])
print(summary(means_infected))
print(summary(means_noninfected))
print(ncol(se[, se$sex == "Female" & se$infection == "InfluenzaA" & se$time == "Day8"]))
saveRDS(se, "GSE96870_se.rds")
rm(se)
se <- readRDS("GSE96870_se.rds")
# Keep the mRNA genes.
se_mRNA <- se[rowData(se)$gbkey == "mRNA" , ]
print(dim(se_mRNA))
# Look up genes.
print(mapIds(org.Mm.eg.db, keys = "497097", column = "SYMBOL", keytype = "ENTREZID"))
keys <- head(keys(hgu95av2.db, "ENTREZID"))
last <- function(x){x[[length(x)]]}
print(mapIds(hgu95av2.db, keys = keys, column = "ALIAS", keytype = "ENTREZID"))
print(mapIds(hgu95av2.db, keys = keys, column = "ALIAS", keytype = "ENTREZID", multiVals = last))
print(mapIds(hgu95av2.db, keys = keys, column = "ALIAS", keytype = "ENTREZID", multiVals = "list"))
# Save the results.
cd <- as.data.frame(colData(se))
write.csv(data.frame(sample = cd$geo_accession, Label = as.character(cd$Label), Group = as.character(cd$Group),
  sex = cd$sex, time = cd$time, infection = cd$infection, mouse = cd$mouse), "samples.csv", row.names = FALSE)
kinds <- as.data.frame(table(rowranges$gbkey), stringsAsFactors = FALSE)
names(kinds) <- c("gbkey", "genes")
write.csv(kinds, "gene_types.csv", row.names = FALSE)
