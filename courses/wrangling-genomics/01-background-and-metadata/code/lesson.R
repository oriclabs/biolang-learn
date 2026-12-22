# Background and metadata: what the course's table says about the clones of the Ara-3
# population of the E. coli long-term evolution experiment, one row a clone, and which three
# of them the course goes on to work with.
library(biolang)

# Read the metadata.
meta <- bl$read_csv("data/Ecoli_metadata_composite.csv")

cat(sprintf("rows %d columns %d\n", nrow(meta), ncol(meta)))
cat(paste(c("columns", names(meta)), collapse = " "), "\n", sep = "")

# How many generations are there?
counts <- table(meta$generation)
generations <- data.frame(generation = as.integer(names(counts)), clones = as.integer(counts))

cat(sprintf("generations %d, from %d to %d\n", nrow(generations), min(generations$generation), max(generations$generation)))

# How many clones use citrate, and how many are mutators?
cit <- sum(meta$cit == "plus", na.rm = TRUE)
mutators <- sum(meta$mutator == "plus", na.rm = TRUE)

cat(sprintf("citrate+ %d\n", cit))
cat(sprintf("mutators %d\n", mutators))

# Which three clones does the course work with?
runs <- c("SRR2589044", "SRR2584863", "SRR2584866")
three <- meta[meta$run %in% runs, c("run", "strain", "generation", "mutator", "cit", "read_type", "read_length", "sequencing_depth")]
three <- three[order(three$generation), ]

cat(sprintf("%s %s generation %g mutator %s %s %g bp depth %g\n", three$run, three$strain, three$generation,
  three$mutator, three$read_type, three$read_length, three$sequencing_depth), sep = "")

# Save the results.
invisible(bl$write_csv(generations, "generations.csv"))

invisible(bl$write_csv(three, "samples.csv"))
