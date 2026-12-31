"""Certified answers of NIST, found with numpy and scipy. The code is ours. Run from the lesson's folder, with data/ beside it."""
import csv

import numpy as np
from scipy import linalg, optimize, stats


def numbers(name):
    return np.loadtxt(f"data/{name}.dat", skiprows=60)


def regression(x, y):
    """Coefficients and standard errors, by QR with each column divided by its length."""
    x = np.column_stack([np.ones(len(y)), x])
    length = np.linalg.norm(x, axis=0)
    q, r = linalg.qr(x / length, mode="economic")
    b = linalg.solve_triangular(r, q.T @ y)
    rest = y - x / length @ b
    spread = np.sqrt(rest @ rest / (len(y) - x.shape[1]))
    return b / length, spread * np.linalg.norm(linalg.inv(r), axis=1) / length


rows = []

# How do you test a program that computes?
y = numbers("NumAcc4")
n = len(y)

# Can a mean and a spread go wrong?
short_way = (np.sum(y**2) - n * y.mean() ** 2) / (n - 1)
print("variance by the short formula", short_way, "and by numpy", y.var(ddof=1))
rows += [("mean", y.mean(), 10000000.2), ("standard deviation", y.std(ddof=1), 0.1)]

# Do nine groups differ when the first thirteen digits are the same?
cells = numbers("SmLs09")
groups = [cells[cells[:, 0] == g, 1] - 1e12 for g in range(1, 10)]
f = stats.f_oneway(*groups).statistic
between = len(groups) - 1
within = sum(map(len, groups)) - len(groups)
rows += [("F of the groups", f, 2001.0), ("R squared of the groups", between * f / (between * f + within), 0.470712773465067)]

# What if the columns say almost the same?
work = numbers("Longley")
b, error = regression(work[:, 1:], work[:, 0])
rows += [("effect of prices", b[1], 15.0618722713733), ("its standard error", error[1], 84.9149257747669)]

# How far does a curve of the tenth degree go?
filip = numbers("Filip")
print("the tenth power with numpy's lstsq:", np.linalg.lstsq(np.vander(filip[:, 1], 11), filip[:, 0], rcond=None)[0][0])
b, _ = regression(np.column_stack([filip[:, 1] ** k for k in range(1, 11)]), filip[:, 0])
rows += [("tenth power of the curve", b[10], -0.402962525080404e-04)]

# What if there is no formula for the answer?
misra = numbers("Misra1a")
b, _ = optimize.curve_fit(lambda x, b1, b2: b1 * (1 - np.exp(-b2 * x)), misra[:, 1], misra[:, 0], p0=[500, 1e-4], x_scale=[500, 1e-4], method="trf", ftol=1e-15, xtol=1e-15, gtol=1e-15)
rows += [("most that is taken up", b[0], 238.94212918), ("how fast it is taken up", b[1], 5.5015643181e-04)]

# How many digits are right?
for question, value, certified in rows:
    off = abs(value - certified) / abs(certified)
    print(f"{question:26} {value:22.15g} {certified:22.15g} {min(15.0, -np.log10(off)) if off else 15.0:5.1f}")
with open("answers.csv", "w", newline="") as out:
    csv.writer(out).writerows([("question", "value"), *((q, repr(float(v))) for q, v, _ in rows)])
