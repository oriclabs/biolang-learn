# Background and metadata in base R: the course's table of Ara-3 clones.

# Read the metadata.
meta <- read.csv("data/Ecoli_metadata_composite.csv")

cat(sprintf("rows %d columns %d\n", nrow(meta), ncol(meta)))
cat("columns", names(meta), "\n")

# How many generations are there?
generations <- as.data.frame(table(generation = meta$generation), responseName = "clones")
generations$generation <- as.integer(as.character(generations$generation))
generations <- generations[order(generations$generation), ]

cat(sprintf("generations %d, from %d to %d\n", nrow(generations), min(generations$generation), max(generations$generation)))

# How many clones use citrate, and how many are mutators?
cit <- sum(meta$cit == "plus")
mutators <- sum(meta$mutator == "plus")

cat(sprintf("citrate+ %d\n", cit))
cat(sprintf("mutators %d\n", mutators))

# Which three clones does the course work with?
runs <- c("SRR2589044", "SRR2584863", "SRR2584866")
three <- meta[meta$run %in% runs, c("run", "strain", "generation", "mutator", "cit", "read_type", "read_length", "sequencing_depth")]
three <- three[order(three$generation), ]

for (i in seq_len(nrow(three))) with(three[i, ], cat(sprintf("%s %s generation %d mutator %s %s %d bp depth %s\n",
  run, strain, generation, mutator, read_type, read_length, format(sequencing_depth))))

# Save the results.
write.csv(generations, "generations.csv", row.names = FALSE)

write.csv(three, "samples.csv", row.names = FALSE)
