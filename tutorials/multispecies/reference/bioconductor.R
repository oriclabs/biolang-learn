# The comparing species tutorial with Biostrings and ape: the expected output.
# https://biolang.dev/docs/tutorials/multispecies.html
suppressPackageStartupMessages({
  library(Biostrings)
  library(ape)
})

# Step 1: read the same gene of six species
genes <- readDNAStringSet("data/primate_cytb.fa")
names(genes) <- sub(" .*", "", names(genes))
bases <- width(genes)[1]
cat(sprintf("species %d, bases %d\n", length(genes), bases))

# Step 2: compare each gene with the human one
for (name in names(genes)[-1]) {
  differences <- neditAt(genes[["human"]], genes[[name]])
  same <- 100 * (1 - differences / bases)
  cat(sprintf("%s %d differences, %.1f%% the same\n", name, differences, same))
}

# Step 3: translate the genes
proteins <- translate(genes, getGeneticCode("2"))
standard <- as.character(translate(genes[["human"]]))
cat(sprintf("mitochondrial code %d letters, standard code %d\n", width(proteins)[1], regexpr("*", standard, fixed = TRUE) - 1))

# Step 4: compare the proteins
counts <- sapply(names(genes)[-1], function(name) neditAt(proteins[["human"]], proteins[[name]]))
cat(paste(names(counts), counts, collapse = ", "))
cat("\n")

# Step 5: measure every pair
distances <- dist.dna(as.DNAbin(genes), model = "raw")
cat(sprintf("chimpanzee to gorilla %.4f\n", as.matrix(distances)["chimpanzee", "gorilla"]))

# Step 6: build the tree
tree <- ladderize(root(nj(distances), "macaque", resolve.root = TRUE), right = FALSE)
cat(gsub(":[0-9.]+", "", write.tree(tree)))
cat("\n")

# Step 7: draw the tree
svg("out/bioconductor-tree.svg")
plot(tree, main = "Cytochrome b of six primates")
invisible(dev.off())
