# The protein tutorial with Bioconductor's Biostrings and pwalign: the expected
# output. https://biolang.dev/docs/tutorials/protein-analysis.html
suppressPackageStartupMessages({
  library(Biostrings)
  library(pwalign)
})

# Biostrings has no weights or charges, so here are the tables ProtParam uses:
# average masses of the residues in daltons, pK values (Bjellqvist et al. 1993)
# and hydropathy (Kyte and Doolittle 1982).
mass <- c(A = 71.0788, R = 156.1875, N = 114.1038, D = 115.0886, C = 103.1388, E = 129.1155, Q = 128.1307,
          G = 57.0519, H = 137.1411, I = 113.1594, L = 113.1594, K = 128.1741, M = 131.1926, F = 147.1766,
          P = 97.1167, S = 87.0782, T = 101.1051, W = 186.2132, Y = 163.1760, V = 99.1326)
hydropathy <- c(A = 1.8, R = -4.5, N = -3.5, D = -3.5, C = 2.5, E = -3.5, Q = -3.5, G = -0.4, H = -3.2, I = 4.5,
                L = 3.8, K = -3.9, M = 1.9, F = 2.8, P = -1.6, S = -0.8, T = -0.7, W = -0.9, Y = -1.3, V = 4.2)
counts <- function(seq) alphabetFrequency(seq)[names(mass)]
weight <- function(seq) sum(counts(seq) * mass) + 18.0153 # and one water
gravy <- function(seq) sum(counts(seq) * hydropathy) / length(seq)
charge <- function(seq, ph = 7) { # these proteins begin with M, whose pK at the start is 7.0
  n <- counts(seq)
  plus <- c(1, n[c("K", "R", "H")]) / (1 + 10^(ph - c(7.0, 10, 12, 5.98)))
  minus <- c(1, n[c("D", "E", "C", "Y")]) / (1 + 10^(c(3.55, 4.05, 4.45, 9, 10) - ph))
  sum(plus) - sum(minus)
}
isoelectric_point <- function(seq) uniroot(function(ph) charge(seq, ph), c(2, 12), tol = 1e-9)$root

# Step 1: read the proteins
proteins <- readAAStringSet("data/haemoglobin.fasta")
names(proteins) <- sapply(strsplit(names(proteins), "[| ]"), `[`, 3)
cat(sprintf("%s %d amino acids\n", names(proteins), width(proteins)), sep = "")
alpha <- proteins[[1]]
beta <- proteins[[2]]
mouse <- proteins[[3]]

# Step 2: what is it made of?
letters <- alphabetFrequency(beta)
cat(sprintf("leucine %d histidine %d cysteine %d\n", letters["L"], letters["H"], letters["C"]))

# Step 3: weight and charge
for (name in names(proteins)) {
  seq <- proteins[[name]]
  cat(sprintf("%s %.1f kDa, isoelectric point %.2f\n", name, weight(seq) / 1000, isoelectric_point(seq)))
}

# Step 4: find a letter
cat(sprintf("cysteines at %s\n", paste(start(matchPattern("C", beta)), collapse = ", ")))

# Step 5: make the sickle cell change
sickle <- xscat(subseq(beta, 1, 6), "V", subseq(beta, 8))
cat(sprintf("healthy %s\n", subseq(beta, 1, 10)))
cat(sprintf("sickle  %s\n", subseq(sickle, 1, 10)))

# Step 6: what does the change do?
data(BLOSUM62)
cat(sprintf("score E to V %d, E to D %d\n", BLOSUM62["E", "V"], BLOSUM62["E", "D"]))
cat(sprintf("charge %.2f to %.2f\n", charge(beta), charge(sickle)))
cat(sprintf("hydropathy %.3f to %.3f\n", gravy(beta), gravy(sickle)))

# Step 7: align the two chains
# Opening a gap costs 10, and each letter in it 1.
both <- pairwiseAlignment(alpha, beta, substitutionMatrix = BLOSUM62, gapOpening = 10, gapExtension = 1)
cat(sprintf("alpha and beta score %.0f\n", score(both)))

# Step 8: compare with the mouse
species <- pairwiseAlignment(beta, mouse, substitutionMatrix = BLOSUM62, gapOpening = 10, gapExtension = 1)
a <- strsplit(as.character(alignedPattern(species)), "")[[1]]
b <- strsplit(as.character(alignedSubject(species)), "")[[1]]
differ <- which(a != b)
cat(sprintf("human and mouse score %.0f, same %d of %d\n", score(species), sum(a == b), length(a)))
cat(sprintf("first differences %s\n", paste(paste0(a[differ], differ, b[differ])[1:5], collapse = " ")))

# Step 9: save a table
table <- data.frame(name = names(proteins), weight = sapply(seq_along(proteins), function(i) weight(proteins[[i]])))
write.csv(table, "out/bioconductor-proteins.csv", row.names = FALSE)
cat(sprintf("saved %d rows\n", nrow(read.csv("out/bioconductor-proteins.csv"))))
