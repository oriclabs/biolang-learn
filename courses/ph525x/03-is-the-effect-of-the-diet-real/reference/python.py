"""The same questions with NumPy, pandas, SciPy and matplotlib, written by us."""
import matplotlib
matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import norm, ttest_ind

plt.rcParams.update({"svg.hashsalt": "lesson", "svg.fonttype": "none", "font.family": "Arial"})

# Read the weights.
mice = pd.read_csv("data/femaleMiceWeights.csv")
chow, hf = (mice.Bodyweight[mice.Diet == d] for d in ("chow", "hf"))
difference = hf.mean() - chow.mean()
print(f"{len(hf)} mice on high-fat food and {len(chow)} on chow: a difference of {difference:.3f} g")

# Divide the difference by its standard error.
print(f"standard error of the mean of the chow mice: {chow.sem():.3f} g")
se = np.sqrt(hf.var() / len(hf) + chow.var() / len(chow))
t = difference / se
print(f"standard error of the difference: {se:.3f} g; t = {t:.3f}")

# Ask the normal curve.
by_normal = 2 * norm.sf(abs(t))
print(f"p-value by the normal curve: {by_normal:.4f}")

# See whether the weights follow a normal curve.
fig, axes = plt.subplots(1, 2, figsize=(10.5, 5.25), layout="constrained")
for ax, v, title in zip(axes, (hf, chow), ("High-fat food", "Chow")):
    ax.plot(norm.ppf((np.arange(len(v)) + 0.5) / len(v)), np.sort(v), "o", color="black", fillstyle="none")
    low, high = np.quantile(v, [0.25, 0.75])
    slope = (high - low) / (2 * norm.ppf(0.75))
    ax.axline((0, low + slope * norm.ppf(0.75)), slope=slope, color="#D95F02")
    ax.set(title=title, xlabel="Theoretical quantiles", ylabel="Sample quantiles", xlim=(-1.9, 1.9))
fig.savefig("weights_qq.svg")


# Ask the t-distribution.
def test(what, a, b):
    r = ttest_ind(a, b, equal_var=False)
    interval = r.confidence_interval(0.95)
    print(f"{what}: t = {r.statistic:.4f}, df = {r.df:.3f}, p-value {r.pvalue:.3e}, 95% interval {interval.low:.3f} to {interval.high:.3f} g")
    return {"what": what, "n_hf": len(a), "n_chow": len(b), "difference": a.mean() - b.mean(), "t": r.statistic, "df": r.df, "pvalue": r.pvalue, "low": interval.low, "high": interval.high}


tests = [test("24 females", hf, chow)]

# Run the test on all mice.
mice = pd.read_csv("data/mice_pheno.csv").dropna()
for what, sexes in (("all mice", "FM"), ("all females", "F"), ("all males", "M")):
    those = mice[mice.Sex.isin(list(sexes))]
    tests.append(test(what, those.Bodyweight[those.Diet == "hf"], those.Bodyweight[those.Diet == "chow"]))

# Save the results.
pd.DataFrame(tests).to_csv("tests.csv", index=False)
pd.DataFrame({"what": ["difference", "standard error", "t", "p-value, normal curve", "p-value, t-distribution"], "value": [difference, se, t, by_normal, tests[0]["pvalue"]]}).to_csv("steps.csv", index=False)
print("saved tests.csv steps.csv")
