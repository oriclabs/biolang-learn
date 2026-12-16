# The statistics tutorial with SciPy and pandas, which Biopython users use for
# statistics: the expected output. https://biolang.dev/docs/tutorials/statistics.html
import pandas as pd
from scipy import stats

# Step 1: read the file
trial = pd.read_csv("data/trial.csv")
groups = {name: trial[trial["group"] == name] for name in ["placebo", "low", "high"]}
print(f"patients {len(trial)}")
print(" ".join(f"{name} {len(rows)}" for name, rows in groups.items()))

# Step 2: describe one column
after = trial["after"]
print(f"mean {after.mean():.2f} median {after.median():.2f}")
print(f"standard deviation {after.std():.2f}")
print(f"middle half {after.quantile(0.25):.2f} to {after.quantile(0.75):.2f}")

# Step 3: compare two groups
placebo, high = groups["placebo"]["after"], groups["high"]["after"]
t = stats.ttest_ind(high, placebo, equal_var=False)
interval = t.confidence_interval()
print(f"placebo mean {placebo.mean():.2f} high mean {high.mean():.2f}")
print(f"difference {high.mean() - placebo.mean():.2f} p {t.pvalue:.4f}")
print(f"95% interval {interval.low:.2f} to {interval.high:.2f}")

# Step 4: the same question, by rank
ranks = stats.mannwhitneyu(high, placebo)
print(f"U {ranks.statistic:.0f} p {ranks.pvalue:.4f}")

# Step 5: before and after, in the same patients
before = groups["high"]["before"]
change = stats.ttest_rel(high, before)
print(f"mean change {(high - before).mean():.2f} p {change.pvalue:.4f}")

# Step 6: three groups at once
anova = stats.f_oneway(placebo, groups["low"]["after"], high)
print(f"F {anova.statistic:.2f} p {anova.pvalue:.4f}")

# Step 7: do two measurements go together?
print(f"Pearson {stats.pearsonr(after, trial['marker']).statistic:.3f}")
print(f"Spearman {stats.spearmanr(after, trial['marker']).statistic:.3f}")

# Step 8: fit a line
line = stats.linregress(trial["dose"], after)
print(f"start {line.intercept:.2f} per mg {line.slope:.3f}")
print(f"R squared {line.rvalue ** 2:.3f}")
print(f"at 15 mg {line.intercept + 15 * line.slope:.2f}")

# Step 9: many tests
pvalues = [0.001, 0.012, 0.028, 0.045, 0.2]
adjusted = stats.false_discovery_control(pvalues)
print(f"adjusted {' '.join(f'{p:.3f}' for p in adjusted)}")
print(f"below 0.05: {sum(p < 0.05 for p in pvalues)} before, {sum(p < 0.05 for p in adjusted)} after")
