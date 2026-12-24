# Judge two samples by Cell Ranger's own numbers. The first figure is the course's own code.
suppressPackageStartupMessages({ library(dplyr); library(ggplot2); library(Seurat) })
save <- function(table, file) write.csv(table, file, row.names = FALSE)

# Read the two reports.
samples <- c("ctrl", "stim")
number <- function(x) as.numeric(gsub("[,%]", "", x))
reports <- lapply(samples, function(s) read.csv(paste0("data/", s, "_metrics_summary.csv"), check.names = FALSE))
metrics <- data.frame(metric = names(reports[[1]]), ctrl = number(unlist(reports[[1]])), stim = number(unlist(reports[[2]])), row.names = NULL)
metrics
save(metrics, "metrics.csv")

# Compare them with the usual limits.
judged <- data.frame(metric = c("Estimated Number of Cells", "Mean Reads per Cell", "Valid Barcodes", "Q30 Bases in Barcode", "Q30 Bases in RNA Read", "Q30 Bases in UMI", "Reads Mapped to Genome"),
                     least = c(500, 20000, 75, 75, 75, 75, 85)) |> left_join(metrics, by = "metric") |>
  mutate(ctrl = ifelse(ctrl >= least, "yes", "no"), stim = ifelse(stim >= least, "yes", "no"))
judged
save(judged, "judged.csv")

# See where the reads fall.
regions <- expand.grid(region = c("Intergenic", "Intronic", "Exonic"), sample = samples, stringsAsFactors = FALSE)
regions$value <- mapply(function(r, s) metrics[metrics$metric == paste("Reads Mapped Confidently to", r, "Regions"), s], regions$region, regions$sample)
regions
svg("regions.svg", 7, 5)
ggplot(regions) + geom_bar(aes(x = sample, y = value, fill = region), position = "stack", stat = "identity") + coord_flip() +
  labs(x = "Sample", y = "Percentage of Reads", title = "Percent of Reads Mapped to Each Region", fill = "Region")
invisible(dev.off())

# Rank the barcodes.
ranked <- bind_rows(lapply(samples, function(s) {
  totals <- sort(Matrix::colSums(Read10X(paste0("data/", s, "_raw_feature_bc_matrix"))), decreasing = TRUE)
  totals <- unname(totals[totals > 0])
  cat(s, length(totals), "barcodes with a count,", sum(totals >= 500), "with at least 500\n")
  data.frame(sample = s, rank = seq_along(totals), umis = totals)
}))
save(ranked |> group_by(sample) |> summarise(barcodes = max(rank), highest = max(umis)), "ranks.csv")
curve <- ranked |> group_by(sample) |> filter(rank == 1 | rank == max(rank) | umis != lag(umis))
svg("ranks.svg", 6, 4)
ggplot(curve, aes(rank, umis, color = sample)) + geom_line() + scale_x_log10() + scale_y_log10() + labs(x = "Barcodes, most counts first", y = "UMI counts") + theme_bw()
invisible(dev.off())
