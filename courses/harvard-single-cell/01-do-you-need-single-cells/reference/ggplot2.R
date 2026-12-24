# The same three calculations in R.
suppressPackageStartupMessages({ library(dplyr); library(ggplot2) })
save <- function(table, file) write.csv(table, file, row.names = FALSE)
draw <- function(plot, file) { svg(file, 5, 4); print(plot); invisible(dev.off()) }

# Average the cells away.
i <- 0:59
kind <- i %/% 20
x <- i %% 20
cells <- data.frame(cell = i + 1, type = c("first", "second", "third")[kind + 1],
                    a = 10 + 12 * kind + 0.4 * x, b = 14 + 12 * kind - 0.4 * x + ((i * 7) %% 5) * 0.4)
# In R, %% binds tighter than *, so i * 7 needs its brackets.
within <- cells |> group_by(cells = type) |> summarise(mean_a = mean(a), mean_b = mean(b), correlation = cor(a, b))
correlations <- rbind(data.frame(cells = "all", mean_a = mean(cells$a), mean_b = mean(cells$b), correlation = cor(cells$a, cells$b)), as.data.frame(within))
correlations
save(correlations, "correlations.csv")
draw(ggplot(cells, aes(a, b, color = type)) + geom_point(size = 2) + labs(x = "Gene A", y = "Gene B") + theme_bw(), "types.svg")

# See how often a gene is missed.
missed <- expand.grid(molecules = c(1, 2, 5, 10, 20, 50), p = c(0.1, 0.3, 0.5))
missed <- missed |> mutate(caught = paste0(100 * p, "%"), row = paste(caught, "of", molecules), missed = (1 - p)^molecules)
missed
save(missed[, c("row", "missed")], "missed.csv")
draw(ggplot(missed, aes(molecules, missed, color = caught)) + geom_line() + geom_point(size = 2) + scale_x_log10(breaks = c(1, 2, 5, 10, 20, 50)) +
  labs(x = "Molecules of the gene in the cell", y = "Chance to see none") + theme_bw(), "missed.svg")

# Look for batches.
group <- rep(c("control", "treated"), each = 4)
days <- list(bad = rep(1:2, each = 4), good = c(1, 1, 2, 2, 1, 1, 2, 2))
design <- do.call(rbind, lapply(names(days), function(plan) {
  counts <- table(days[[plan]], group)
  data.frame(row = paste0(plan, " plan, day ", rownames(counts)), control = counts[, "control"], treated = counts[, "treated"])
}))
design
save(design, "design.csv")
