# Principal components by hand, for four cells and two genes. The course's own code, with the tables written by us.
suppressPackageStartupMessages(library(tidyverse))
save <- function(table, file) write.csv(table, file, row.names = FALSE)

# Make four cells.
cells <- c("Cell_1", "Cell_2", "Cell_3", "Cell_4")
Gene_A <- c(0, 12, 65, 23)
Gene_B <- c(4, 30, 57, 18)
expression_tibble <- tibble(cells, Gene_A, Gene_B)
expression_tibble
plot <- function(table, x, y, limits, title, labels, centre = NULL) {
  p <- ggplot(table, aes(x = .data[[x]], y = .data[[y]], label = cells)) + geom_point(color = "cornflowerblue")
  if (!is.null(centre)) p <- p + annotate(geom = "point", x = centre[1], y = centre[2], color = "red", size = 3)
  p <- p + geom_text(hjust = 0, vjust = -1)
  if (!is.null(centre)) p <- p + annotate(geom = "text", x = centre[1], y = centre[2], color = "red", label = "New Center", hjust = 0, vjust = -1)
  p + xlim(limits[1], limits[2]) + ylim(limits[3], limits[4]) + theme_bw() + xlab(labels[1]) + ylab(labels[2]) + ggtitle(title) + theme(plot.title = element_text(hjust = 0.5))
}
draw <- function(p, file) { svg(file, 7, 5); print(p); invisible(dev.off()) }
genes <- c("Gene A", "Gene B")
draw(plot(expression_tibble, "Gene_A", "Gene_B", c(0, 80, 0, 80), "Example Expression Values from Four Cells", genes), "raw.svg")

# Move the centre to zero.
center_of_data <- c(Gene_A = mean(expression_tibble$Gene_A), Gene_B = mean(expression_tibble$Gene_B))
center_of_data
draw(plot(expression_tibble, "Gene_A", "Gene_B", c(0, 80, 0, 80), "Example Expression Values from Four Cells", genes, center_of_data), "centre.svg")
recentered_expression_tibble <- expression_tibble %>% mutate(Gene_A = Gene_A - center_of_data["Gene_A"], Gene_B = Gene_B - center_of_data["Gene_B"])
recentered_expression_tibble
save(recentered_expression_tibble, "centred.csv")
draw(plot(recentered_expression_tibble, "Gene_A", "Gene_B", c(-50, 50, -50, 50), "Example Re-centered Expression Values from Four Cells", genes, c(0, 0)), "centred.svg")

# Measure how the genes vary together.
recentered_expression_matrix <- recentered_expression_tibble %>% column_to_rownames("cells") %>% as.matrix()
cov_matrix <- cov(recentered_expression_matrix)
cov_matrix
save(data.frame(gene = rownames(cov_matrix), cov_matrix), "covariance.csv")
by_hand <- (1 / (4 - 1)) * ((0 - 25) * (4 - 27.25) + (12 - 25) * (30 - 27.25) + (65 - 25) * (57 - 27.25) + (23 - 25) * (18 - 27.25))
cat("by hand:", by_hand, "\n")

# Find the directions.
eig <- eigen(cov_matrix)
eig
(cov_matrix - eig$values[1] * diag(2)) %*% eig$vectors[, 1]

# Turn the cells.
pc_scores <- recentered_expression_matrix %*% eig$vectors
colnames(pc_scores) <- c("PC_1", "PC_2")
pc_scores
pct_var_explained <- (eig$values / sum(eig$values)) * 100
names(pct_var_explained) <- c("PC_1", "PC_2")
pct_var_explained
axis <- function(share) paste0("PC ", 1:2, " (Variance Explained ", round(share, digits = 2), "%)")
pc_scores_tibble <- pc_scores %>% as.data.frame() %>% rownames_to_column("cells") %>% as_tibble()
draw(plot(pc_scores_tibble, "PC_1", "PC_2", c(-50, 50, -12, 12), "PCA of Expression Values from Four Cells", axis(pct_var_explained)), "by_hand.svg")

# Compare with the ready-made function.
prcomp_PCA <- expression_tibble %>% column_to_rownames("cells") %>% prcomp()
prcomp_PCA$center
prcomp_eigenvalues <- prcomp_PCA$sdev ** 2
prcomp_eigenvalues
prcomp_PCA$rotation
prcomp_PCA$x
prcomp_tibble <- prcomp_PCA$x %>% as.data.frame() %>% rownames_to_column("cells") %>% as_tibble()
draw(plot(prcomp_tibble, "PC1", "PC2", c(-50, 50, -12, 12), "PCA of Expression Values from Four Cells", axis(prcomp_eigenvalues / sum(prcomp_eigenvalues) * 100)), "ready_made.svg")

# For the tables, each direction is turned so that its weight for gene A is positive.
turned <- function(vectors) sweep(vectors, 2, sign(vectors[1, ]), "*")
directions <- function(values, vectors, way) { v <- turned(unname(vectors)); data.frame(what = paste(way, c("PC_1", "PC_2")), eigenvalue = values, percent = 100 * values / sum(values), gene_a = v[1, ], gene_b = v[2, ]) }
save(rbind(directions(eig$values, eig$vectors, "by hand"), directions(prcomp_eigenvalues, prcomp_PCA$rotation, "ready-made")), "directions.csv")
scores <- recentered_expression_matrix %*% turned(eig$vectors)
save(data.frame(cell = cells, pc_1 = scores[, 1], pc_2 = scores[, 2]), "scores.csv")
