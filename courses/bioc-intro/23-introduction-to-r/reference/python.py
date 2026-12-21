"""The course's episode "Introduction to R", step by step in plain Python with numpy and
matplotlib (no BioLang). numpy's random numbers are not R's or BioLang's: only their kind
(spread, range) can be compared.
"""
import math
import statistics

import matplotlib
matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np

# Do arithmetic.
print(3 + 5, 12 / 7)
# Create objects.
weight_kg = 57.5
weight_lb = 2.2 * weight_kg
mass, age = 47.5 * 2.0, 122 - 20
print(weight_lb, mass / age)
# Call functions.
print(round(3.14159), round(3.14159, 2))
# Make vectors.
weight_g = [30, 50, 60, 65, 82, 90]
print(weight_g, len(weight_g))
# See how types mix.
for values in ([1, 2, 3, "a"], [1, 2, 3, True, False], ["a", "b", "c", True], [1, 2, 3, "4"]):
    print([type(v).__name__ for v in values])
# Pick values.
molecules = ["dna", "rna", "peptide", "protein"]
print(molecules[1], [molecules[i] for i in (2, 1)], molecules[1:], [m for i, m in enumerate(molecules) if i not in (0, 2)])
weight_g = np.array([21, 34, 39, 54, 55])
print(weight_g[weight_g > 50], weight_g[(weight_g < 30) | (weight_g > 50)])
molecules = ["dna", "rna", "protein", "peptide"]
print([m in ("rna", "dna", "metabolite", "peptide", "glycerol") for m in molecules])
# Compare text.
print("four" > "five")
# Name the values.
x = dict(zip("ABCDE", [1, 5, 3, 5, 10]))
print(list(x), x["A"], x["C"])
# Handle missing values.
heights = np.array([63, 69, 60, 65, np.nan, 68, 61, 70, 61, 59, 64, 69, 63, 63, np.nan, 72, 65, 64, 70, 63, 65])
print(np.nanmedian(heights), int((heights[~np.isnan(heights)] > 67).sum()))
# Make sequences.
print(np.zeros(3), np.repeat(-1, 5), np.tile([1, 2, 3], 5), np.repeat([1, 2, 3], 5))
print(np.arange(1, 21, 2), np.arange(1, 6), np.linspace(1, 20, 3))
# Draw random numbers.
rng = np.random.default_rng(1)
print(rng.permutation(np.arange(1, 11)), rng.choice(np.arange(1, 6), 10, replace=True))
for mean, sd, file in ((0, 1, "normal_0_1.svg"), (100, 5, "normal_100_5.svg")):
    draws = rng.normal(mean, sd, 1000)
    print(f"N({mean}, {sd}) mean {draws.mean():.2f} sd {draws.std(ddof=1):.2f}")
    # A Gaussian kernel density with R's default bandwidth (bw.nrd0).
    iqr = np.subtract(*np.percentile(draws, [75, 25]))
    bw = 0.9 * min(draws.std(ddof=1), iqr / 1.34) * len(draws) ** -0.2
    grid = np.linspace(draws.min() - 3 * bw, draws.max() + 3 * bw, 512)
    dens = np.exp(-0.5 * ((grid[:, None] - draws) / bw) ** 2).sum(axis=1) / (len(draws) * bw * math.sqrt(2 * math.pi))
    fig, ax = plt.subplots(figsize=(6, 6))
    ax.plot(grid, dens, color="black")
    ax.set_xlabel(f"N({mean}, {sd})")
    ax.set_ylabel("Density")
    fig.savefig(file)
    plt.close(fig)
