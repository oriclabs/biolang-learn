"""The lesson in pandas, NumPy and SciPy, written by us. Run from the lesson's folder, with data/
beside it."""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import norm

# Read the plan.
plan = pd.read_excel("data/exp_design_table.xlsx")[["sample", "treatment", "sex", "replicate"]]
print(f"{len(plan)} samples, {plan['treatment'].nunique()} treatments")
for treatment, n in plan["treatment"].value_counts().sort_index().items():
    print(f"treatment {treatment}: {n} replicates")

# See what reads and replicates buy.
# The chance to notice a gene that rises 1.5 times, with one read of it in every million.
DIFFERS = 0.1
def chance(replicates, million):
    shift = np.log(1.5) / np.sqrt(2 / replicates * (1 / million + DIFFERS))
    return norm.cdf(shift - 1.96) + norm.cdf(-shift - 1.96)
chances = pd.DataFrame([{"setting": f"{n} x {m}", "replicates": n, "million": m, "chance": round(chance(n, m), 4)} for n in [2, 3, 4, 6, 12] for m in range(5, 65, 5)])
for n, m in [(3, 20), (3, 40), (6, 20), (12, 10)]:
    print(f"{n} replicates, {m} million reads each: {chance(n, m) * 100:.0f}%")
fig, ax = plt.subplots(figsize=(8, 5))
for n, rows in chances.groupby("replicates"):
    ax.plot(rows["million"], rows["chance"] * 100, "o-", label=n)
ax.set(title="Replicates help more than reads", xlabel="Million reads per sample", ylabel="Chance to notice the gene, %")
ax.legend(title="Replicates", loc="center left", bbox_to_anchor=(1, 0.5))
fig.savefig("chances.svg", bbox_inches="tight")

# Fill the batches in the order of the list.
# RNA can be taken from two samples at a time, so there are six batches.
in_order = plan.assign(batch=[f"group{i // 2 + 1}" for i in range(len(plan))])
for batch, rows in in_order.groupby("batch"):
    print(f"{batch}: {' '.join(rows['treatment'])}")

# Ask whether the treatments can still be told apart.
# A plan is confounded when its design has fewer independent columns than columns.
def judge(name, plan):
    design = pd.get_dummies(plan[["treatment", "batch"]], drop_first=True, dtype=float)
    design.insert(0, "all", 1.0)
    x = design.to_numpy()
    independent = np.linalg.matrix_rank(x)
    clear = independent == x.shape[1]
    error = round(np.sqrt(np.linalg.inv(x.T @ x)[1, 1]), 4) if clear else None
    return {"plan": name, "batches": plan["batch"].nunique(), "columns": x.shape[1], "independent": independent, "confounded": "no" if clear else "yes", "error": error}
first = judge("in order", in_order)
print(f"in order: {first['columns']} columns, {first['independent']} independent, confounded: {first['confounded']}")

# Mix the treatments in every batch.
batch_of = dict(zip([1, 5, 2, 9, 6, 10, 3, 7, 4, 11, 8, 12], np.repeat(range(1, 7), 2)))
mixed = plan.assign(batch=[f"group{batch_of[i + 1]}" for i in range(len(plan))])
for batch, rows in mixed.groupby("batch"):
    print(f"{batch}: {' '.join(rows['treatment'])}, {' '.join(rows['sex'])}")
second = judge("mixed", mixed)
print(f"mixed: {second['columns']} columns, {second['independent']} independent, confounded: {second['confounded']}")

# Compare with batches of three.
of_three = plan.assign(batch="group" + plan["replicate"].astype(str))
plans = [first, second, judge("batches of three", of_three)]
for p in plans:
    print(f"{p['plan']}: " + ("no answer" if p["error"] is None else f"error of B against A {p['error']:.2f}"))

# Share the work between two people.
final = mixed.assign(researcher=mixed["batch"].map(lambda b: "AB" if int(b[-1]) % 2 else "CD"))
shares = final.groupby(["researcher", "treatment"]).size().reset_index(name="samples")
for r in shares.itertuples():
    print(f"{r.researcher}, treatment {r.treatment}: {r.samples} samples")

chances.to_csv("chances.csv", index=False)
pd.DataFrame(plans).to_csv("plans.csv", index=False)
final.to_csv("final_plan.csv", index=False)
shares.assign(share=shares["researcher"] + " " + shares["treatment"])[["share", "researcher", "treatment", "samples"]].to_csv("shares.csv", index=False)
