# The lesson in R, written by us. Run from the lesson's folder, with data/ beside it.
suppressPackageStartupMessages({library(readxl); library(dplyr); library(ggplot2)})

# Read the plan.
plan <- read_excel("data/exp_design_table.xlsx") |> select(sample, treatment, sex, replicate)
cat(nrow(plan), " samples, ", n_distinct(plan$treatment), " treatments\n", sep = "")
with(count(plan, treatment), cat(paste0("treatment ", treatment, ": ", n, " replicates\n"), sep = ""))

# See what reads and replicates buy.
# The chance to notice a gene that rises 1.5 times, with one read of it in every million.
differs <- 0.1
chance <- function(replicates, million) {
  shift <- log(1.5) / sqrt(2 / replicates * (1 / million + differs))
  pnorm(shift - 1.96) + pnorm(-shift - 1.96)
}
chances <- expand.grid(million = seq(5, 60, 5), replicates = c(2, 3, 4, 6, 12)) |>
  transmute(setting = paste(replicates, "x", million), replicates, million, chance = round(chance(replicates, million), 4))
n <- c(3, 3, 6, 12); m <- c(20, 40, 20, 10)
cat(sprintf("%d replicates, %d million reads each: %.0f%%\n", as.integer(n), as.integer(m), chance(n, m) * 100), sep = "")
picture <- ggplot(chances, aes(million, chance * 100, colour = factor(replicates))) + geom_line() + geom_point() +
  labs(title = "Replicates help more than reads", x = "Million reads per sample", y = "Chance to notice the gene, %", colour = "Replicates")
ggsave("chances.svg", picture, width = 8, height = 5, device = grDevices::svg)

# Fill the batches in the order of the list.
# RNA can be taken from two samples at a time, so there are six batches.
in_order <- plan |> mutate(batch = paste0("group", (row_number() - 1) %/% 2 + 1))
members <- function(plan) plan |> summarise(treatments = paste(treatment, collapse = " "), sexes = paste(sex, collapse = " "), .by = batch) |> arrange(batch)
with(members(in_order), cat(paste0(batch, ": ", treatments, "\n"), sep = ""))

# Ask whether the treatments can still be told apart.
# A plan is confounded when its design has fewer independent columns than columns.
judge <- function(name, plan) {
  design <- model.matrix(~ treatment + batch, plan)
  independent <- qr(design)$rank
  clear <- independent == ncol(design)
  error <- if (clear) round(sqrt(solve(crossprod(design))[2, 2]), 4) else NA
  data.frame(plan = name, batches = n_distinct(plan$batch), columns = ncol(design), independent, confounded = if (clear) "no" else "yes", error)
}
first <- judge("in order", in_order)
cat("in order: ", first$columns, " columns, ", first$independent, " independent, confounded: ", first$confounded, "\n", sep = "")

# Mix the treatments in every batch.
mixed <- plan |> mutate(batch = paste0("group", c(1, 2, 4, 5, 1, 3, 4, 6, 2, 3, 5, 6)))
with(members(mixed), cat(paste0(batch, ": ", treatments, ", ", sexes, "\n"), sep = ""))
second <- judge("mixed", mixed)
cat("mixed: ", second$columns, " columns, ", second$independent, " independent, confounded: ", second$confounded, "\n", sep = "")

# Compare with batches of three.
of_three <- plan |> mutate(batch = paste0("group", replicate))
plans <- bind_rows(first, second, judge("batches of three", of_three))
with(plans, cat(paste0(plan, ": ", ifelse(is.na(error), "no answer", sprintf("error of B against A %.2f", error)), "\n"), sep = ""))

# Share the work between two people.
final <- mixed |> mutate(researcher = ifelse(batch %in% c("group1", "group3", "group5"), "AB", "CD"))
shares <- count(final, researcher, treatment, name = "samples") |> mutate(share = paste(researcher, treatment), .before = 1)
with(shares, cat(paste0(researcher, ", treatment ", treatment, ": ", samples, " samples\n"), sep = ""))

save_table <- function(t, file) write.csv(t, file, row.names = FALSE, na = "")
save_table(chances, "chances.csv")
save_table(plans, "plans.csv")
save_table(final, "final_plan.csv")
save_table(shares, "shares.csv")
