"""Introduction to R, in Python with BioLang: values, names, functions, vectors, missing
values, sequences and random numbers, as the course's episode works through them.
No data file: every value is typed in or drawn at random, as the course does.
"""
import statistics

import biolang as bl

low = lambda xs: " ".join(str(x).lower() if isinstance(x, bool) else str(x) for x in xs)

# Do arithmetic.
print(f"3 + 5 = {3 + 5}")
print(f"12 / 7 = {12 / 7:.6f}")

# Create objects.
weight_kg = 55
print(f"weight_kg {weight_kg}, in pounds {2.2 * weight_kg:.1f}")
weight_kg = 57.5
weight_lb = 2.2 * weight_kg
print(f"weight_kg {weight_kg:.1f}, weight_lb {weight_lb:.1f}")
# The course's quiz: which values do mass and age end with?
mass = 47.5
age = 122
mass = mass * 2.0
age = age - 20
mass_index = mass / age
print(f"mass {mass:.1f} age {age} mass_index {mass_index:.6f}")

# Call functions.
# Python's round() of a whole-number result gives an int, as BioLang's does.
print(f"round(3.14159) {round(3.14159)}")
print(f"round(3.14159, 2) {round(3.14159, 2)}")

# Make vectors.
weight_g = [50, 60, 65, 82]
molecules = ["dna", "rna", "protein"]
print(f"weight_g {low(weight_g)} ({len(weight_g)} values)")
print(f"molecules {' '.join(molecules)} ({len(molecules)} values)")
weight_g = [30] + weight_g + [90]
print(f"weight_g {low(weight_g)}")

# See how types mix.
# R turns a vector of mixed values into one type; a Python list keeps each value's own.
# BioLang's typeof() names each value's type once it is in BioLang.
num_char = [1, 2, 3, "a"]
num_logical = [1, 2, 3, True, False]
char_logical = ["a", "b", "c", True]
tricky = [1, 2, 3, "4"]
for name, values in [("num_char", num_char), ("num_logical", num_logical), ("char_logical", char_logical), ("tricky", tricky)]:
    print(f"{name} types {' '.join(bl.typeof(v) for v in values)}")

# Pick values.
# Python counts from 0: R's molecules[2] is molecules[1] here.
molecules = ["dna", "rna", "peptide", "protein"]
print(f"second {molecules[1]}; third and second {' '.join(molecules[i] for i in [2, 1])}")
print(f"more {' '.join(molecules[i] for i in [0, 1, 2, 1, 0, 3])}")
without = lambda drop: [m for i, m in enumerate(molecules) if i not in drop]
print(f"all but the first {' '.join(without([0]))}; all but the 1st and 3rd {' '.join(without([0, 2]))}")
weight_g = [21, 34, 39, 54, 55]
keep = [True, False, True, True, False]
print(f"by a mask {low(w for w, k in zip(weight_g, keep) if k)}")
print(f"tests {low(w > 50 for w in weight_g)}")
print(f"above 50 {low(w for w in weight_g if w > 50)}")
print(f"below 30 or above 50 {low(w for w in weight_g if w < 30 or w > 50)}")
print(f"at least 30 and 21 {len([w for w in weight_g if w >= 30 and w == 21])} values")
molecules = ["dna", "rna", "protein", "peptide"]
wanted = ["rna", "dna", "metabolite", "peptide", "glycerol"]
print(f"rna or dna {' '.join(m for m in molecules if m == 'rna' or m == 'dna')}")
print(f"in the list {low(m in wanted for m in molecules)}")
print(f"those {' '.join(m for m in molecules if m in wanted)}")

# Compare text.
# Text is compared letter by letter: "four" comes after "five" as "o" comes after "i".
print(f"\"four\" > \"five\" {str('four' > 'five').lower()}")

# Name the values.
# R's named vector is a Python dict: each value is reached by its name.
x = {"A": 1, "B": 5, "C": 3, "D": 5, "E": 10}
print(f"names {' '.join(x)}")
print(f"A and C {x['A']} {x['C']}")

# Handle missing values.
# None is Python's missing value: leave it out before computing, as na.rm = TRUE does.
heights = [2, 4, 4, None, 6]
present = [h for h in heights if h is not None]
print(f"mean {statistics.mean(present):.1f} max {max(present)} without the missing value")
heights = [63, 69, 60, 65, None, 68, 61, 70, 61, 59, 64, 69, 63, 63, None, 72, 65, 64, 70, 63, 65]
heights_no_na = [h for h in heights if h is not None]
print(f"{len(heights_no_na)} heights, median {statistics.median(heights_no_na):.1f}, above 67: {len([h for h in heights_no_na if h > 67])}")

# Make sequences.
print(f"three zeros {low([0] * 3)}; two false {low([False] * 2)}")
print(f"rep(-1, 5) {low([-1] * 5)}")
print(f"rep(c(1, 2, 3), 5) {low([1, 2, 3] * 5)}")
print(f"each 5 times {low(v for v in [1, 2, 3] for _ in range(5))}")
print(f"seq(1, 20, by = 2) {low(range(1, 21, 2))}")
print(f"1:5 {low(range(1, 6))}")
# R's seq(1, 20, length.out = 3): three numbers spaced evenly from 1 to 20.
print(f"three from 1 to 20 {' '.join(f'{1 + i * (20 - 1) / 2:.1f}' for i in range(3))}")

# Draw random numbers.
# A seed makes the draws the same every run. BioLang's generator is not R's: the numbers
# differ from the course's, but every language here gets BioLang's.
bl.set_seed(123)
first = bl.sample(list(range(1, 11)), 10)
bl.set_seed(123)
again = bl.sample(list(range(1, 11)), 10)
print(f"the same seed, the same order: {str(first == again).lower()}; all of 1 to 10: {str(sorted(first) == list(range(1, 11))).lower()}")
bl.set_seed(1)
with_replacement = [bl.random_int(1, 5) for _ in range(10)]
print(f"ten draws from 1 to 5, all in range: {str(all(1 <= v <= 5 for v in with_replacement)).lower()}")
bl.set_seed(1)
n01 = bl.rnorm(1000)
n100 = bl.rnorm(1000, 100, 5)
print(f"N(0, 1) mean {statistics.mean(n01):.2f} sd {statistics.stdev(n01):.2f}; N(100, 5) mean {statistics.mean(n100):.1f} sd {statistics.stdev(n100):.1f}")
bl.save_svg(bl.density(n01, {"title": "", "xlab": "N(0, 1)", "theme": "base"}), "normal_0_1.svg")
bl.save_svg(bl.density(n100, {"title": "", "xlab": "N(100, 5)", "theme": "base"}), "normal_100_5.svg")
print("saved normal_0_1.svg normal_100_5.svg")
