# The same three calculations in Python.
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def save(table, file):
    table.to_csv(file, index=False)


# Average the cells away.
i = np.arange(60)
kind, x = i // 20, i % 20
cells = pd.DataFrame({"cell": i + 1, "type": np.array(["first", "second", "third"])[kind],
                      "a": 10 + 12 * kind + 0.4 * x, "b": 14 + 12 * kind - 0.4 * x + (i * 7 % 5) * 0.4})
rows = [("all", cells)] + list(cells.groupby("type"))
correlations = pd.DataFrame([{"cells": name, "mean_a": t.a.mean(), "mean_b": t.b.mean(), "correlation": t.a.corr(t.b)} for name, t in rows])
print(correlations)
save(correlations, "correlations.csv")
fig, ax = plt.subplots(figsize=(5, 4))
for name, t in cells.groupby("type"):
    ax.scatter(t.a, t.b, label=name)
ax.set(xlabel="Gene A", ylabel="Gene B")
ax.legend(title="type")
fig.savefig("types.svg")

# See how often a gene is missed.
molecules = np.array([1, 2, 5, 10, 20, 50])
missed = pd.DataFrame([{"row": f"{round(p * 100)}% of {m}", "caught": f"{round(p * 100)}%", "molecules": m, "missed": (1 - p) ** m}
                       for p in (0.1, 0.3, 0.5) for m in molecules])
print(missed)
save(missed[["row", "missed"]], "missed.csv")
fig, ax = plt.subplots(figsize=(5, 4))
for name, t in missed.groupby("caught"):
    ax.plot(t.molecules, t.missed, "o-", label=name)
ax.set_xscale("log")
ax.set_xticks(molecules, molecules)
ax.set(xlabel="Molecules of the gene in the cell", ylabel="Chance to see none")
ax.legend(title="caught")
fig.savefig("missed.svg")

# Look for batches.
group = np.repeat(["control", "treated"], 4)
plans = {"bad": np.array([1, 1, 1, 1, 2, 2, 2, 2]), "good": np.array([1, 1, 2, 2, 1, 1, 2, 2])}
design = pd.DataFrame([{"row": f"{plan} plan, day {day}", "control": int(((days == day) & (group == "control")).sum()),
                        "treated": int(((days == day) & (group == "treated")).sum())} for plan, days in plans.items() for day in (1, 2)])
print(design)
save(design, "design.csv")
