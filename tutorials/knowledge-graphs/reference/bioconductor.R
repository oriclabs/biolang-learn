# Knowledge graphs: the proteins around p53, as a network, with igraph.
suppressPackageStartupMessages(library(igraph))

show_parts <- function(g) {
  parts <- split(V(g)$name, components(g)$membership)
  writeLines(sort(vapply(parts, \(part) paste(sort(part), collapse = " "), "")))
}

# Step 1: which proteins touch each other
interactions <- read.delim("data/p53_interactions.tsv")
cat(nrow(interactions), "interactions\n")

# Step 2: a graph of the surest ones
g <- graph_from_data_frame(interactions[interactions$score >= 0.95, ], directed = FALSE)
cat(sprintf("%d proteins, %d interactions\n", vcount(g), ecount(g)))

# Step 3: the neighbours of p53
cat("TP53 touches ", paste(sort(neighbors(g, "TP53")$name), collapse = ", "), "\n", sep = "")
cat("and BAX:", if (are_adjacent(g, "TP53", "BAX")) "yes\n" else "no\n")

# Step 4: the best connected
degrees <- degree(g)
degrees <- degrees[order(-degrees, names(degrees))]
cat(paste(names(degrees), degrees)[1:3], sep = "\n")

# Step 5: a way through the network
cat(paste(shortest_paths(g, "RB1", "BAX")$vpath[[1]]$name, collapse = " - "), "\n", sep = "")

# Step 6: the parts it is made of
show_parts(g)

# Step 7: the same with the less sure ones
show_parts(graph_from_data_frame(interactions, directed = FALSE))

# Step 8: without p53
show_parts(delete_vertices(g, "TP53"))

# Step 9: one part by itself
repair <- induced_subgraph(g, c("BRCA1", "BRCA2", "PALB2", "RAD51"))
cat(sprintf("%d proteins, %d interactions\n", vcount(repair), ecount(repair)))

# Step 10: who controls whom
controls <- make_graph(c("TP53", "MDM2", "MDM2", "TP53", "TP53", "CDKN1A", "CDKN1A", "CDK2",
                         "CDK2", "RB1", "RB1", "E2F1", "E2F1", "CCNE1", "CCNE1", "CDK2"))
cat(paste(shortest_paths(controls, "TP53", "CCNE1")$vpath[[1]]$name, collapse = " > "), "\n", sep = "")
way <- suppressWarnings(shortest_paths(controls, "CCNE1", "TP53"))$vpath[[1]]$name
cat("back: ", if (length(way) == 0) "no way" else paste(way, collapse = " > "), "\n", sep = "")
