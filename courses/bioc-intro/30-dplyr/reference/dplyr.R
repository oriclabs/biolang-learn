# The course's own code, episode "Manipulating and analysing data with dplyr" (30-dplyr.Rmd),
# chunk by chunk. Changes: the data is read from data/; print() shows what the course's console
# shows; the tables the other programs write are saved with write_csv(). Chunks that only
# install packages or show a picture are left out. The three tidyverse packages the episode
# uses are loaded by name rather than through library("tidyverse").
for (p in c("dplyr", "tidyr", "readr")) suppressPackageStartupMessages(library(p, character.only = TRUE))
options(dplyr.summarise.inform = FALSE)
# Read the table.
rna <- read_csv("data/rnaseq.csv", show_col_types = FALSE)
print(rna)
# Pick columns.
print(select(rna, gene, sample, tissue, expression))
print(select(rna, -tissue, -organism))
# Pick rows.
print(filter(rna, sex == "Male"))
print(filter(rna, sex == "Male" & infection == "NonInfected"))
genes <- select(rna, gene, hsapiens_homolog_associated_gene_name)
print(filter(genes, is.na(hsapiens_homolog_associated_gene_name)))
print(filter(genes, !is.na(hsapiens_homolog_associated_gene_name)))
# Join steps with pipes.
rna3 <- rna |>
  filter(sex == "Male") |>
  select(gene, sample, tissue, expression)
print(rna3)
print(rna |>
  filter(expression > 50000,
         sex == "Female",
         time == 0 ) |>
  select(gene, sample, time, expression, age))
# Make new columns.
print(rna |>
  mutate(time_hours = time * 24,
         time_mn = time_hours * 60) |>
  select(time, time_hours, time_mn))
print(rna |>
  mutate(expression = log(expression)) |>
  select(gene, chromosome_name, phenotype_description, sample, expression) |>
  filter(chromosome_name == "X" | chromosome_name == "Y") |>
  filter(!is.na(phenotype_description)) |>
  filter(expression > 5))
# Summarise groups.
print(rna |>
  group_by(gene) |>
  summarise(mean_expression = mean(expression)))
print(rna |>
  group_by(sample) |>
  summarise(mean_expression = mean(expression)))
print(rna |>
  group_by(gene, infection, time) |>
  summarise(mean_expression = mean(expression),
            median_expression = median(expression)))
dok3 <- rna |>
  filter(gene == "Dok3") |>
  group_by(time) |>
  summarise(mean = mean(expression))
print(dok3)
write_csv(dok3, "dok3.csv")
# Count.
print(rna |> count(infection))
counts <- rna |>
  count(infection, time) |>
  arrange(desc(n))
print(counts)
write_csv(select(counts, time, infection, n), "infection_counts.csv")
print(rna |> count(sample))
seq_depth <- rna |>
  group_by(sample) |>
  summarise(seq_depth = sum(expression)) |>
  arrange(desc(seq_depth))
print(seq_depth)
write_csv(seq_depth, "seq_depth.csv")
biotypes <- rna |>
  filter(sample == "GSM2545336") |>
  count(gene_biotype) |>
  arrange(desc(n))
print(biotypes)
write_csv(biotypes, "biotypes.csv")
print(rna |>
  filter(phenotype_description == "abnormal DNA methylation") |>
  group_by(gene, time) |>
  summarise(mean_expression = mean(log(expression))) |>
  arrange())
# Pivot wider.
rna_exp <- rna |>
  select(gene, sample, expression)
rna_wide <- rna_exp |>
  pivot_wider(names_from = sample,
              values_from = expression)
print(rna_wide)
write_csv(rna_wide, "rna_wide.csv")
rna_with_missing_values <- rna |>
  select(gene, sample, expression) |>
  filter(gene %in% c("Asl", "Apod", "Cyp2d22")) |>
  filter(sample %in% c("GSM2545336", "GSM2545337", "GSM2545338")) |>
  arrange(sample) |>
  filter(!(gene == "Cyp2d22" & sample != "GSM2545338"))
print(rna_with_missing_values)
print(rna_with_missing_values |>
  pivot_wider(names_from = sample,
              values_from = expression))
filled <- rna_with_missing_values |>
  pivot_wider(names_from = sample,
              values_from = expression,
              values_fill = 0)
print(filled)
write_csv(filled, "wide_filled.csv")
# Pivot longer.
rna_long <- rna_wide |>
    pivot_longer(names_to = "sample",
                 values_to = "expression",
                 -gene)
print(rna_long)
wide_with_NA <- rna_with_missing_values |>
  pivot_wider(names_from = sample,
              values_from = expression)
print(wide_with_NA |>
    pivot_longer(names_to = "sample",
                 values_to = "expression",
                 -gene))
rna1 <- rna |>
  select(gene, mouse, expression) |>
  pivot_wider(names_from = mouse, values_from = expression)
print(rna1)
print(rna1 |>
  pivot_longer(names_to = "mouse_id", values_to = "counts", -gene))
rna_1 <- rna |>
  filter(chromosome_name == "Y" | chromosome_name == "X") |>
  group_by(sex, chromosome_name) |>
  summarise(mean = mean(expression)) |>
  pivot_wider(names_from = sex,
              values_from = mean)
print(rna_1)
write_csv(rna_1, "sex_chromosomes.csv")
print(rna_1 |>
  pivot_longer(names_to = "gender",
               values_to = "mean",
               -chromosome_name))
# Compare the times.
rna_time <- rna |>
  group_by(gene, time) |>
  summarise(mean_exp = mean(expression)) |>
  pivot_wider(names_from = time,
              values_from = mean_exp)
print(rna_time |> select(gene, `4`))
print(rna_time |>
  rename("time0" = `0`, "time4" = `4`, "time8" = `8`) |>
  select(gene, time4))
fold <- rna_time |>
  mutate(time_8_vs_0 = `8` / `0`, time_8_vs_4 = `8` / `4`)
print(fold)
print(fold |>
  pivot_longer(names_to = "comparisons",
               values_to = "Fold_changes",
               time_8_vs_0:time_8_vs_4))
write_csv(rename(fold, "time0" = `0`, "time4" = `4`, "time8" = `8`), "rna_time.csv")
# Join tables.
rna_mini <- rna |>
   select(gene, sample, expression) |>
   head(10)
annot1 <- read_csv(file = "data/annot1.csv", show_col_types = FALSE)
joined <- full_join(rna_mini, annot1)
print(joined)
write_csv(joined, "joined.csv")
annot2 <- read_csv(file = "data/annot2.csv", show_col_types = FALSE)
print(full_join(rna_mini, annot2, by = c("gene" = "external_gene_name")))
annot3 <- read_csv("data/annot3.csv", show_col_types = FALSE)
print(full_join(rna_mini, annot3))
# Save the table.
write_csv(rna_wide, file = "rna_wide.csv")
