# The course's own code, episode "Introduction to R" (23-starting-with-r.Rmd), chunk by chunk.
# Changes: print() shows what the course's console shows; the two density plots go to SVG
# files; chunks that only open help pages or show an error on purpose are left out.
# Do arithmetic.
print(3 + 5)
print(12 / 7)
# Create objects.
weight_kg <- 55
print(2.2 * weight_kg)
weight_kg <- 57.5
print(2.2 * weight_kg)
weight_lb <- 2.2 * weight_kg
mass <- 47.5
age  <- 122
mass <- mass * 2.0
age  <- age - 20
mass_index <- mass/age
print(mass_index)
# Call functions.
print(round(3.14159))
print(args(round))
print(round(3.14159, digits = 2))
print(round(3.14159, 2))
print(round(digits = 2, x = 3.14159))
# Make vectors.
weight_g <- c(50, 60, 65, 82)
molecules <- c("dna", "rna", "protein")
print(length(weight_g)); print(length(molecules))
print(class(weight_g)); print(class(molecules))
str(weight_g); str(molecules)
weight_g <- c(weight_g, 90)
weight_g <- c(30, weight_g)
print(weight_g)
# See how types mix.
num_char <- c(1, 2, 3, "a")
num_logical <- c(1, 2, 3, TRUE, FALSE)
char_logical <- c("a", "b", "c", TRUE)
tricky <- c(1, 2, 3, "4")
print(class(num_char)); print(num_char)
print(class(num_logical)); print(num_logical)
print(class(char_logical)); print(char_logical)
print(class(tricky)); print(tricky)
num_logical <- c(1, 2, 3, TRUE)
char_logical <- c("a", "b", "c", TRUE)
combined_logical <- c(num_logical, char_logical)
print(combined_logical)
# Pick values.
molecules <- c("dna", "rna", "peptide", "protein")
print(molecules[2])
print(molecules[c(3, 2)])
more_molecules <- molecules[c(1, 2, 3, 2, 1, 4)]
print(more_molecules)
print(molecules[-1])
print(molecules[-c(1, 3)])
print(molecules[c(-1, -3)])
weight_g <- c(21, 34, 39, 54, 55)
print(weight_g[c(TRUE, FALSE, TRUE, TRUE, FALSE)])
print(weight_g > 50)
print(weight_g[weight_g > 50])
print(weight_g[weight_g < 30 | weight_g > 50])
print(weight_g[weight_g >= 30 & weight_g == 21])
molecules <- c("dna", "rna", "protein", "peptide")
print(molecules[molecules == "rna" | molecules == "dna"])
print(molecules %in% c("rna", "dna", "metabolite", "peptide", "glycerol"))
print(molecules[molecules %in% c("rna", "dna", "metabolite", "peptide", "glycerol")])
# Compare text.
print("four" > "five")
# Name the values.
x <- c(1, 5, 3, 5, 10)
print(names(x))
names(x) <- c("A", "B", "C", "D", "E")
print(names(x))
print(x[c(1, 3)])
print(x[c("A", "C")])
# Handle missing values.
heights <- c(2, 4, 4, NA, 6)
print(mean(heights)); print(max(heights))
print(mean(heights, na.rm = TRUE)); print(max(heights, na.rm = TRUE))
print(heights[!is.na(heights)])
print(na.omit(heights))
print(heights[complete.cases(heights)])
heights <- c(63, 69, 60, 65, NA, 68, 61, 70, 61, 59, 64, 69, 63, 63, NA, 72, 65, 64, 70, 63, 65)
heights_no_na <- heights[!is.na(heights)]
heights_no_na <- na.omit(heights)
print(median(heights, na.rm = TRUE))
heights_above_67 <- heights_no_na[heights_no_na > 67]
print(length(heights_above_67))
# Make sequences.
print(numeric(3)); print(numeric(10)); print(numeric(0))
print(character(2)); print(logical(2))
print(rep(-1, 5)); print(rep(NA, 5))
print(rep(c(1, 2, 3), 5))
print(rep(c(1, 2, 3), each = 5))
print(sort(rep(c(1, 2, 3), 5)))
print(seq(from = 1, to = 20, by = 2))
print(seq(1, 5, 1)); print(seq(1, 5)); print(1:5)
print(seq(from = 1, to = 20, length.out = 3))
# Draw random numbers.
set.seed(1)
print(sample(1:10))
print(sample(letters, 5))
print(sample(1:5, 10, replace = TRUE))
print(sample(1:10)); print(sample(1:10))
set.seed(123); print(sample(1:10))
set.seed(123); print(sample(1:10))
set.seed(1); print(sample(1:10))
set.seed(1); print(sample(1:10))
svg("normal_0_1.svg", 6, 6)
plot(density(rnorm(1000)), main = "", sub = "N(0, 1)")
invisible(dev.off())
svg("normal_100_5.svg", 6, 6)
plot(density(rnorm(1000, 100, 5)), main = "", sub = "N(100, 5)")
invisible(dev.off())
print(rnorm(5))
print(rnorm(5, 2, 2))
print(rnorm(5, 100, 5))
