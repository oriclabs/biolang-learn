# The RNAseq123 workflow's "Gene set testing with camera" in Python: numpy, scipy and pandas, with
# voom and the moderated t tests as in the lesson before, camera written from Wu & Smyth (2012)
# and limma's help pages (the t statistics made normal deviates by Hill's approximation, as
# camera does), rdata to read the gene sets as R saved them, and matplotlib for the barcode plot.
import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rdata
from scipy import optimize, special, stats

# Read, filter and normalise the counts, and fit the model.
files = ["GSM1545535_10_6_5_11.txt", "GSM1545536_9_6_5_11.txt", "GSM1545538_purep53.txt",
         "GSM1545539_JMS8-2.txt", "GSM1545540_JMS8-3.txt", "GSM1545541_JMS8-4.txt",
         "GSM1545542_JMS8-5.txt", "GSM1545544_JMS9-P7c.txt", "GSM1545545_JMS9-P8c.txt"]
tables = [pd.read_csv(f"data/{f}.gz", sep="\t") for f in files]
samples = [f[11:].replace(".txt", "") for f in files]
genes = tables[0]["EntrezID"].astype(str).to_numpy()
counts = np.column_stack([t["Count"].to_numpy(dtype=float) for t in tables])
group = np.array(["LP", "ML", "Basal", "Basal", "ML", "LP", "Basal", "ML", "LP"])
lane = np.array(["L004", "L004", "L004", "L006", "L006", "L006", "L006", "L008", "L008"])


def filter_by_expr(y, group, min_count=10, min_total=15, large_n=10, min_prop=0.7):
    """edgeR's filterByExpr() with a group, from its help page."""
    lib = y.sum(axis=0)
    smallest = min(np.unique(group, return_counts=True)[1])
    needed = large_n + (smallest - large_n) * min_prop if smallest > large_n else smallest
    cutoff = min_count / np.median(lib) * 1e6
    above = (y / lib * 1e6 >= cutoff).sum(axis=1)
    return (above >= needed - 1e-14) & (y.sum(axis=1) >= min_total - 1e-14)


def within(values, n, trim):
    ranks = pd.Series(values).rank(method="average").to_numpy()
    cut = np.floor(n * trim)
    return (ranks >= cut + 1) & (ranks <= n - cut)


def tmm(y, lib, trim_m=0.3, trim_a=0.05):
    """TMM factors (Robinson & Oshlack 2010), scaled to multiply to one."""
    used = (y > 0).any(axis=1)
    q75 = np.array([np.percentile(y[used, j] / lib[j], 75) for j in range(y.shape[1])])
    ref = int(np.argmin(np.abs(q75 - q75.mean())))

    def pair(k):
        a, b = y[:, k], y[:, ref]
        both = (a > 0) & (b > 0)
        a, b = a[both], b[both]
        pa, pb = a / lib[k], b / lib[ref]
        m_ = np.log2(pa / pb)
        a_ = (np.log2(pa) + np.log2(pb)) / 2
        var = (lib[k] - a) / lib[k] / a + (lib[ref] - b) / lib[ref] / b
        if np.all(np.abs(m_) < 1e-6):
            return 1.0
        k_ = within(m_, len(m_), trim_m) & within(a_, len(m_), trim_a)
        return 2 ** (np.sum(m_[k_] / var[k_]) / np.sum(1 / var[k_]))

    factors = np.array([pair(k) for k in range(y.shape[1])])
    return factors / np.exp(np.mean(np.log(factors)))


keep = filter_by_expr(counts, group)
x = counts[keep]
kept = genes[keep]
lib = x.sum(axis=0)
factors = tmm(x, lib)
L = lib * factors
print(f"genes: {len(kept)}")

levels = ["Basal", "LP", "ML"]
design = np.column_stack([(group == g).astype(float) for g in levels] +
                         [(lane == l).astype(float) for l in ["L006", "L008"]])
columns = levels + ["laneL006", "laneL008"]
names = ["BasalvsLP", "BasalvsML", "LPvsML"]
contrasts = np.zeros((5, 3))
contrasts[:3] = [[1, 1, 0], [-1, 0, 1], [0, -1, -1]]

def lowess(x, y, f=2 / 3, iterations=3):
    """Cleveland's LOWESS (1979): local lines with tricube weights over the f share of the points
    nearest each x, then robustness passes with bisquare weights; points within 1% of the range
    of the last one fitted are filled in by straight lines."""
    o = np.argsort(x, kind="stable")
    x, y = np.asarray(x, float)[o], np.asarray(y, float)[o]
    n, span = len(x), x[-1] - x[0]
    delta, ns = 0.01 * span, max(2, min(n, int(f * n + 1e-7)))
    ys, rw = np.zeros(n), np.ones(n)

    def fit_at(i, left, right, robust):
        xs = x[i]
        h = max(xs - x[left], x[right] - xs)
        j = left
        while j < n and (x[j] <= xs or abs(x[j] - xs) <= 0.999 * h):
            j += 1
        idx = np.arange(left, j)
        r = np.abs(x[idx] - xs)
        w = np.where(r <= 0.001 * h, 1.0, np.where(r <= 0.999 * h, (1 - (r / max(h, 1e-300)) ** 3) ** 3, 0.0))
        if robust:
            w = w * rw[idx]
        if w.sum() <= 0:
            return y[i]
        w = w / w.sum()
        if h > 0:
            centre = np.sum(w * x[idx])
            spread = np.sum(w * (x[idx] - centre) ** 2)
            if np.sqrt(spread) > 0.001 * span:
                w = w * ((xs - centre) / spread * (x[idx] - centre) + 1)
        return np.sum(w * y[idx])

    for step in range(iterations + 1):
        left, right, last, i = 0, ns - 1, -1, 0
        while True:
            if right < n - 1 and x[i] - x[left] > x[right + 1] - x[i]:
                left, right = left + 1, right + 1
                continue
            ys[i] = fit_at(i, left, right, step > 0)
            if last < i - 1:
                alpha = (x[last + 1:i] - x[last]) / (x[i] - x[last])
                ys[last + 1:i] = alpha * ys[i] + (1 - alpha) * ys[last]
            last, k = i, i + 1
            while k < n and x[k] <= x[last] + delta:
                if x[k] == x[last]:
                    ys[k] = ys[last]
                    last = k
                k += 1
            i = max(last + 1, k - 1)
            if last >= n - 1:
                break
        residuals = np.abs(y - ys)
        if step == iterations:
            break
        cmad = 6 * np.median(residuals)
        if cmad < 1e-7 * residuals.mean():
            break
        rw = np.where(residuals <= 0.001 * cmad, 1.0,
                      np.where(residuals <= 0.999 * cmad, (1 - (residuals / cmad) ** 2) ** 2, 0.0))
    return x, ys


n_samples, p = design.shape
E = np.log2((x + 0.5) / (L + 1) * 1e6)
beta = np.linalg.lstsq(design, E.T, rcond=None)[0].T
sigma = np.sqrt(((E - beta @ design.T) ** 2).sum(axis=1) / (n_samples - p))
sx = E.mean(axis=1) + np.mean(np.log2(L + 1)) - np.log2(1e6)
sy = np.sqrt(sigma)
span = 1.0 if len(sx) < 50 else 0.3 + 0.7 * (50 / len(sx)) ** (1 / 3)
line_x, line_y = lowess(sx, sy, span)
ux, where = np.unique(line_x, return_inverse=True)
uy = np.bincount(where, line_y) / np.bincount(where)
fitted_count = beta @ design.T + np.log2(L + 1) - np.log2(1e6)
weights = 1 / np.interp(fitted_count, ux, uy) ** 4

# Weighted least squares for each gene; unscaled standard deviations from its own (X'WX)^-1.
coef = np.zeros((len(E), p))
stdev = np.zeros((len(E), p))
wsigma = np.zeros(len(E))
for g in range(len(E)):
    xtw = design.T * weights[g]
    inverse = np.linalg.inv(xtw @ design)
    coef[g] = inverse @ xtw @ E[g]
    stdev[g] = np.sqrt(np.diag(inverse))
    r = E[g] - design @ coef[g]
    wsigma[g] = np.sqrt(np.sum(weights[g] * r * r) / (n_samples - p))
# contrasts.fit: the contrasts' standard deviations through the correlation of the unweighted fit.
unweighted = np.linalg.inv(design.T @ design)
cor = unweighted / np.sqrt(np.outer(np.diag(unweighted), np.diag(unweighted)))
ccoef = coef @ contrasts
csu = np.sqrt(np.einsum("ik,gi,ij,gj,jk->gk", contrasts, stdev, cor, stdev, contrasts))
# eBayes: the prior from the residual variances' logs (Smyth 2004).
d = n_samples - p
z = np.log(wsigma ** 2) - special.digamma(d / 2) + np.log(d / 2)
excess = np.sum((z - z.mean()) ** 2) / (len(z) - 1) - special.polygamma(1, d / 2)
d0 = 2 * optimize.brentq(lambda t: special.polygamma(1, t) - excess, 1e-8, 1e8)
s0 = np.exp(z.mean() + special.digamma(d0 / 2) - np.log(d0 / 2))
post = (d0 * s0 + d * wsigma ** 2) / (d0 + d)
se = csu * np.sqrt(post)[:, None]
t = ccoef / se
pv = 2 * stats.t.sf(np.abs(t), d0 + d)


# Read the gene sets.
c2 = rdata.read_rda("data/mouse_c2_v5p1.rda")["Mm.c2"]
print(f"gene sets: {len(c2)}")
row_of = {g: i for i, g in enumerate(kept)}
index = {}
for name, members in c2.items():
    rows = sorted({row_of[g] for g in np.asarray(members).astype(str) if g in row_of})
    if rows:
        index[name] = np.array(rows)
print(f"gene sets with a gene of the data: {len(index)}")


# Test each gene set with camera.
def bh(p):
    order = np.argsort(p)[::-1]
    adjusted = np.minimum.accumulate(p[order] * len(p) / np.arange(len(p), 0, -1))
    out = np.empty_like(p)
    out[order] = np.minimum(adjusted, 1)
    return out


def hill(t, df):
    """The normal deviate with t's tail probability, by Hill (1970) as Brophy (1987) gives it."""
    a = df - 0.5
    b = 48 * a * a
    w = np.sqrt(a * np.log1p(t * t / df))
    z = w + (w ** 3 + 3 * w) / b - (4 * w ** 7 + 33 * w ** 5 + 240 * w ** 3 + 855 * w) / (10 * b * (b + 0.8 * w ** 4 + 100))
    return np.sign(t) * z


def camera(k, correlation=0.01):
    # Each gene's own variance of the contrast, c'(X'WX)^-1 c, and its moderated t.
    c = contrasts[:, k]
    variance = np.empty(len(E))
    for g in range(len(E)):
        variance[g] = c @ np.linalg.inv((design.T * weights[g]) @ design) @ c
    stat = hill(coef @ c / np.sqrt(variance * post), d0 + d)
    n = len(stat)
    mean, var = stat.mean(), stat.var(ddof=1)
    rows = []
    for name, rows_in in index.items():
        m = len(rows_in)
        delta = n / (n - m) * (stat[rows_in].mean() - mean)
        pooled = ((n - 1) * var - delta ** 2 * m * (n - m) / n) / (n - 2)
        tt = delta / np.sqrt(pooled * ((1 + (m - 1) * correlation) / m + 1 / (n - m)))
        rows.append((name, m, "Up" if tt > 0 else "Down", 2 * stats.t.sf(abs(tt), n - 2)))
    out = pd.DataFrame(rows, columns=["term", "size", "direction", "p_value"])
    out["fdr"] = bh(out["p_value"].to_numpy())
    return out.sort_values("p_value", kind="stable").reset_index(drop=True)


cam = {}
for k, name in enumerate(names):
    cam[name] = camera(k)
    print(name)
    print(cam[name].head(5).to_string(index=False))

# Draw a barcode plot.
def tricube_moving_average(x, span):
    """limma's tricubeMovingAverage as its output shows it: a half-width of floor(span * n / 2),
    weights (1 - u^3)^3 with u = |j| / hw * (2hw + 1) / (2hw + 2), the window cut off at the ends."""
    hw = int(np.floor(span * len(x) / 2))
    if hw == 0:
        return x.astype(float)
    j = np.arange(-hw, hw + 1)
    w = (1 - (np.abs(j) / hw * (2 * hw + 1) / (2 * hw + 2)) ** 3) ** 3
    return np.convolve(x, w, mode="same") / np.convolve(np.ones(len(x)), w, mode="same")


stat = t[:, names.index("LPvsML")]
place = np.empty(len(stat), int)
place[np.argsort(stat, kind="stable")] = np.arange(1, len(stat) + 1)
down_set = index["LIM_MAMMARY_LUMINAL_MATURE_DN"]
up_set = np.setdiff1d(index["LIM_MAMMARY_LUMINAL_MATURE_UP"], down_set)
n = len(stat)
fig, ax = plt.subplots(figsize=(6, 6))
low, high = int((stat < -np.sqrt(2)).sum()), int((stat > np.sqrt(2)).sum())
for a, b, colour in ((low + 0.5, n - high + 0.5, "lightgray"), (0.5, low + 0.5, "lightblue"),
                     (n - high + 0.5, n + 0.5, "pink")):
    ax.add_patch(plt.Rectangle((a, -0.5), b - a, 1, color=colour, linewidth=0))
width = float(np.clip(50 / max(len(up_set), len(down_set)), 0.2, 1.9)) * 0.75
ax.vlines(np.sort(place[up_set]), 0, 1, color="red", linewidth=width)
ax.vlines(np.sort(place[down_set]), -1, 0, color="blue", linewidth=width)
for rows, sign, colour in ((up_set, 1, "red"), (down_set, -1, "blue")):
    member = np.zeros(n)
    member[place[rows] - 1] = 1
    worm = tricube_moving_average(member, 0.45) / member.mean()
    ax.plot(np.arange(1, n + 1), sign * (1.1 + worm / worm.max()), color=colour, linewidth=1.5)
    ax.axhline(sign * (1.1 + 1 / worm.max()), color="black", linewidth=0.75, linestyle="--")
    ax.text(-0.09 * n, sign * 1.6, "Enrichment", rotation=90, ha="center", va="center", fontsize=8.4)
    for value, label in ((1.1, "0"), (2.1, f"{np.floor(worm.max() * 10 + 0.5) / 10:g}")):
        ax.text(-0.06 * n, sign * value, label, rotation=90, ha="center", va="center", fontsize=8.4)
ax.text(-0.01 * n, 0, "Down", rotation=90, ha="right", va="center", fontsize=10.2)
ax.text(1.01 * n, 0, "Up", rotation=90, ha="left", va="center", fontsize=10.2)
ticks = 1 + (n - 1) * np.arange(11) / 10
ax.set_xticks(ticks, [f"{q:.2f}" for q in np.quantile(stat, np.arange(11) / 10)], rotation=90, fontsize=8.4)
ax.set(xlim=(-0.04 * n, 1.04 * n), ylim=(-2.268, 2.268), xlabel="Statistic", yticks=[])
ax.set_title("LPvsML", fontweight="bold")
for side in ("top", "right", "left"):
    ax.spines[side].set_visible(False)
fig.savefig("barcode.svg")
plt.close(fig)

# Save the results.
for name, file in [("BasalvsLP", "camera_basal_vs_lp.csv"), ("BasalvsML", "camera_basal_vs_ml.csv"),
                   ("LPvsML", "camera_lp_vs_ml.csv")]:
    cam[name].to_csv(file, index=False)
