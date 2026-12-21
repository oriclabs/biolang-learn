# The course's own code, episode "Data Wrangling and Analyses with Tidyverse" (05-dplyr.Rmd),
# chunk by chunk. Changes: the data is read from data/; print() shows what the course's
# console shows, with nrow() for long results; the two tables are written with the columns the
# other programs write. The chunks that install packages are left out.
suppressPackageStartupMessages({ library("dplyr"); library("tidyr"); library("readr") })
# Read the table.
variants <- read_csv("data/combined_tidy_vcf.csv", show_col_types = FALSE)
glimpse(variants)
# Pick columns.
print(select(variants, sample_id, REF, ALT, DP))
print(ncol(select(variants, -CHROM)))
print(colnames(select(variants, ends_with("B"))))
variants_subset <- select(variants, POS, contains("i"))
variants_result <- select(variants_subset, -Indiv, -FILTER)
print(colnames(variants_result))
variants_result <- select(variants, POS, contains("i"), -Indiv, -FILTER)
print(colnames(variants_result))
# Pick rows.
print(nrow(filter(variants, sample_id == "SRR2584863")))
print(nrow(filter(variants, REF %in% c("T", "G"))))
print(nrow(filter(variants, INDEL)))
print(nrow(filter(variants, !is.na(IDV))))
print(nrow(filter(variants, QUAL >= 100)))
print(nrow(filter(variants, sample_id == "SRR2584863", QUAL >= 100)))
print(nrow(filter(variants, sample_id == "SRR2584863", (MQ >= 50 | QUAL >= 100))))
print(nrow(filter(variants, POS >= 1e6 & POS <= 2e6, QUAL > 200, !INDEL)))
# Chain the steps with pipes.
SRR2584863_variants <- variants %>%
  filter(sample_id == "SRR2584863") %>%
  select(REF, ALT, DP)
print(SRR2584863_variants)
print(SRR2584863_variants %>% slice(1:6))
print(SRR2584863_variants %>% slice(10:25))
print(variants %>%
 filter(sample_id == "SRR2584863" & DP >= 10) %>%
 slice(5:11) %>%
 select(sample_id, DP, REF, ALT, POS))
# Add a column.
print(variants %>%
 mutate(POLPROB = 1 - 10 ^ -(QUAL/10)) %>%
 select(sample_id, POS, QUAL, POLPROB))
# Count and sum up groups.
print(variants %>% group_by(sample_id) %>% tally())
print(variants %>% count(sample_id))
print(variants %>% count(INDEL))
depth <- variants %>%
  group_by(sample_id) %>%
  summarize(
    mean_DP = mean(DP),
    median_DP = median(DP),
    min_DP = min(DP),
    max_DP = max(DP))
print(depth)
write.csv(depth, "depth.csv", row.names = FALSE)
# Reshape the table between long and wide.
variants_wide <- variants %>%
  group_by(sample_id, CHROM) %>%
  summarize(mean_DP = mean(DP), .groups = "drop_last") %>%
  pivot_wider(names_from = sample_id, values_from = mean_DP)
print(variants_wide)
write.csv(variants_wide, "variants_wide.csv", row.names = FALSE)
print(variants_wide %>%
  pivot_longer(-CHROM, names_to = "sample_id", values_to = "mean_DP"))
