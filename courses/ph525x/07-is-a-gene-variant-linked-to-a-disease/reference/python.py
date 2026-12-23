"""The same questions with NumPy, pandas, SciPy and statsmodels, written by us."""
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.stats import chi2_contingency, fisher_exact, hypergeom
from statsmodels.genmod.families import Binomial

# Taste the tea.
guessed = pd.DataFrame({"right": range(5), "chance": hypergeom.pmf(range(5), 8, 4, 4)})
for g in guessed.itertuples():
    print(f"{g.right} of 4 right: {g.chance:.4f}")
tea = fisher_exact([[3, 1], [1, 3]], alternative="greater").pvalue
print(f"3 or more right by guessing: p-value {tea:.4f}")

# Count people in a table.
people = [(g, d) for g, d, n in (("AA/Aa", "control", 180), ("AA/Aa", "cases", 20), ("aa", "control", 40), ("aa", "cases", 10)) for _ in range(n)]
people = pd.DataFrame(people, columns=["genotype", "disease"])
counts = pd.crosstab(people.genotype, people.disease).loc[["AA/Aa", "aa"], ["control", "cases"]]
for genotype, (control, cases) in counts.iterrows():
    print(f"{genotype}: {control} controls, {cases} cases")

# Compare the odds.
odds = counts.cases / counts.control
ratio = odds["aa"] / odds["AA/Aa"]
print(f"odds of the disease: {odds['aa']:.3f} for aa, {odds['AA/Aa']:.3f} for AA/Aa; odds ratio {ratio:.2f}")

# Compare with what chance expects.
test = chi2_contingency(counts)
print(f"expected cases: {test.expected_freq[0, 1]:.0f} and {test.expected_freq[1, 1]:.0f}; chi-square {test.statistic:.3f}, p-value {test.pvalue:.4f}")
plain = chi2_contingency(counts, correction=False).pvalue
exact = fisher_exact(counts).pvalue
print(f"without the correction p-value {plain:.4f}; Fisher's exact test {exact:.4f}")

# Take ten times as many people.
growing = pd.DataFrame([(250 * k, ratio, chi2_contingency(counts * k).pvalue) for k in (1, 2, 5, 10)], columns=["people", "odds_ratio", "pvalue"])
for g in growing.itertuples():
    print(f"{g.people} people: odds ratio {g.odds_ratio:.2f}, p-value {g.pvalue:.2e}")

# Give the odds ratio an interval.
people["sick"] = (people.disease == "cases").astype(int)
fit = smf.glm("sick ~ C(genotype, Treatment('AA/Aa'))", people, family=Binomial()).fit()
logit = pd.DataFrame({"term": ["intercept", "aa"], "estimate": fit.params.values, "error": fit.bse.values, "z": fit.tvalues.values, "pvalue": fit.pvalues.values})
for t in logit.itertuples():
    print(f"{t.term}: {t.estimate:.4f}, standard error {t.error:.4f}, z {t.z:.3f}, p-value {t.pvalue:.4f}")
ends = np.exp(logit.estimate[1] + np.array([-2, 2]) * logit.error[1])
print(f"odds ratio {np.exp(logit.estimate[1]):.2f}, interval {ends[0]:.2f} to {ends[1]:.2f}")

# Save the results.
guessed.to_csv("tea.csv", index=False)
growing.to_csv("growing.csv", index=False)
logit.to_csv("logit.csv", index=False)
pd.DataFrame({"what": ["p-value of the tea test", "odds ratio", "chi-square", "p-value, chi-square", "p-value without the correction", "p-value, Fisher's exact test", "lower end", "upper end"],
              "value": [tea, ratio, test.statistic, test.pvalue, plain, exact, *ends]}).to_csv("tests.csv", index=False)
print("saved tea.csv growing.csv logit.csv tests.csv")
