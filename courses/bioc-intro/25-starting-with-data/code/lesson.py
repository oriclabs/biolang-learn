"""Starting with data: an RNA-seq table of mouse genes, read and looked at, then factors,
tables of mixed types, matrices, dates and lists, as the course's episode works through them.

Expression of 1,474 genes in 22 samples of mouse cerebellum and spinal cord, after
influenza infection (Blackmore and others, 2017). One row per gene and sample.
"""
import statistics
import string
from datetime import date, timedelta

import biolang as bl
import pandas as pd

# Read the table.
# BioLang reads the CSV file; pandas holds it.
rna = bl.read_csv("data/rnaseq.csv").to_pandas()
print(f"dim {rna.shape[0]} {rna.shape[1]}")
print(f"first genes {' '.join(rna['gene'].head(6))}")

# Look at its columns.
names = list(rna.columns)
print(f"columns {' '.join(names)}")
print(f"{rna['gene'].nunique()} genes, {rna['sample'].nunique()} samples")

# Pick rows and columns.
# R counts rows and columns from 1, pandas' iloc from 0: R's rna[1, 6] is iloc[0, 5].
print(f"[1, 1] {rna.iloc[0, 0]}; [1, 6] {rna.iloc[0, 5]}")
print(f"first three of column 7 {' '.join(rna.iloc[0:3, 6])}")
n_rows = len(rna)
row_text = lambda r: f"{rna.iloc[r, 0]} {rna.iloc[r, 1]} {rna.iloc[r, 2]}"
print(f"row 200 {row_text(199)}")
print(f"last row {row_text(n_rows - 1)}")
# R's rna[n_rows / 2, ] takes row 16214: R drops the half of 16214.5.
print(f"middle row {row_text(n_rows // 2 - 1)}")
rna_head = rna.head(6)
print(f"without the first column {len(rna.drop(columns=names[0]).columns)} columns; head {len(rna_head)} rows")
rna_head[["gene", "sample", "expression", "sex", "infection", "time"]].to_csv("rna_head.csv", index=False)

# Make factors.
# R's factor keeps categories with a fixed order of levels; here a list of levels does.
sex = ["male", "female", "female", "male", "female"]
levels = sorted(set(sex))
print(f"levels {' '.join(levels)} ({len(levels)})")
levels = ["male", "female"]
print(f"counts {', '.join(f'{l} {sex.count(l)}' for l in levels)}")

def bars(values, order):
    return bl.layered_plot(pd.DataFrame({"sex": values}), {
        "x": "sex", "x_levels": order, "theme": "base", "width": 504, "height": 504,
        "xlabel": "", "ylabel": "", "legend": False, "layers": [{"geom": "bar"}],
    })

bl.save_svg(bars(sex, levels), "sex.svg")
# New names for the levels: male becomes M, female F.
renamed = ["M" if s == "male" else "F" for s in sex]
print(f"renamed {' '.join(renamed)}")
bl.save_svg(bars(renamed, ["M", "F"]), "sex_mf.svg")

# Mix types in a table.
# BioLang's typeof() names each value's type once it is in BioLang.
country_climate = pd.DataFrame({
    "country": ["Canada", "Panama", "South Africa", "Australia"],
    "climate": ["cold", "hot", "temperate", "hot/temperate"],
    "temperature": ["10", "30", "18", "15"],
    "northern_hemisphere": ["TRUE", "TRUE", "FALSE", "FALSE"],
    "has_kangaroo": [0, 0, 0, 1],
})
print(f"country_climate {len(country_climate)} rows; temperature is {bl.typeof(country_climate['temperature'][0])}, has_kangaroo is {bl.typeof(int(country_climate['has_kangaroo'][0]))}")

# Make a matrix.
# R fills matrix(1:9, ncol = 3) column by column: 1, 2, 3 go down the first column.
m = [[1 + r + 3 * c for c in range(3)] for r in range(3)]
print(f"matrix rows {' / '.join(' '.join(map(str, row)) for row in m)}")
bl.set_seed(123)
draws = bl.rnorm(3000)
big = [[draws[r + 1000 * c] for c in range(3)] for r in range(1000)]
print(f"random matrix {len(big)} {len(big[0])}")

# Work with dates.
# lubridate's ymd() reads year-month-day text; dmy() day-month-year.
def ymd(text):
    y, m_, d = map(int, text.split("-"))
    return date(y, m_, d)

def dmy(text):
    d, m_, y = map(int, text.split("-"))
    return date(y, m_, d)

print(f"my_date {ymd('2015-01-01')}")
x = pd.DataFrame({
    "year": [1996, 1992, 1987, 1986, 2000, 1990, 2002, 1994, 1997, 1985],
    "month": [2, 3, 3, 10, 1, 8, 3, 4, 5, 5],
    "day": [24, 8, 1, 5, 8, 17, 13, 10, 11, 24],
    "value": [4, 5, 1, 9, 3, 8, 10, 2, 6, 7],
})
pasted = [f"{r.year}-{r.month}-{r.day}" for r in x.itertuples()]
print(f"pasted {' '.join(pasted)}")
x["date"] = [ymd(p) for p in pasted]
print(f"dates {' '.join(str(d) for d in x['date'])}")
sorted_dates = sorted(x["date"])
# The median date lies halfway between the 5th and 6th: count the days from the earliest.
days = [(d - sorted_dates[0]).days for d in sorted_dates]
middle = sorted_dates[0] + timedelta(days=int(statistics.median(days) // 1))
print(f"earliest {sorted_dates[0]} median {middle} latest {sorted_dates[9]}")
from_dmy = [dmy(f"{r.day}-{r.month}-{r.year}") for r in x.itertuples()]
print(f"day first gives the same {str(from_dmy == list(x['date'])).lower()}")
x.to_csv("dates.csv", index=False)

# Keep different things in a list.
# A list can hold values of any kind: numbers, letters, a table and another list.
l = [list(range(1, 11)), list(string.ascii_lowercase), x, [1, 2, 3]]
print(f"list of {len(l)}; first {' '.join(map(str, l[0]))}; letters {len(l[1])}; table rows {len(l[2])}")

# Save the table.
rna.head(6)[["gene", "sample", "expression"]].to_csv("my_rna.csv", index=False)
print("saved rna_head.csv dates.csv my_rna.csv sex.svg sex_mf.svg")
