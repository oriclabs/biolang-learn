# The RNAseq123 workflow's "Differential expression analysis" in Python: numpy, scipy and pandas,
# with voom written from Law et al. (2014) and limma's help pages, LOWESS from Cleveland (1979),
# the moderated t tests from Smyth (2004), treat from McCarthy & Smyth (2009), and matplotlib
# and scipy's clustering for the figures.
import sqlite3

import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from scipy import optimize, special, stats
from scipy.cluster import hierarchy

# Read, filter and normalise the counts.
files = ["GSM1545535_10_6_5_11.txt", "GSM1545536_9_6_5_11.txt", "GSM1545538_purep53.txt",
         "GSM1545539_JMS8-2.txt", "GSM1545540_JMS8-3.txt", "GSM1545541_JMS8-4.txt",
         "GSM1545542_JMS8-5.txt", "GSM1545544_JMS9-P7c.txt", "GSM1545545_JMS9-P8c.txt"]
tables = [pd.read_csv(f"data/{f}.gz", sep="\t") for f in files]
samples = [f[11:].replace(".txt", "") for f in files]
genes = tables[0]["EntrezID"].astype(str).to_numpy()
counts = np.column_stack([t["Count"].to_numpy(dtype=float) for t in tables])
group = np.array(["LP", "ML", "Basal", "Basal", "ML", "LP", "Basal", "ML", "LP"])
lane = np.array(["L004", "L004", "L004", "L006", "L006", "L006", "L006", "L008", "L008"])
with sqlite3.connect("file:data/org.Mm.eg.sqlite?mode=ro", uri=True) as db:
    symbols = dict(db.execute("SELECT g.gene_id, i.symbol FROM genes g JOIN gene_info i ON g._id = i._id").fetchall())
with sqlite3.connect("file:data/TxDb.Mmusculus.UCSC.mm10.knownGene.sqlite?mode=ro", uri=True) as db:
    chroms = {}
    for gene, chrom in db.execute("SELECT g.gene_id, t.tx_chrom FROM gene g JOIN transcript t ON g._tx_id = t._tx_id "
                                  "GROUP BY g.gene_id, t.tx_chrom ORDER BY g.gene_id, MIN(t._tx_id)"):
        chroms.setdefault(gene, chrom)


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
added = 2 * L / L.mean()
lcpm = np.log2((x + added) / (L + 2 * added) * 1e6)
print(f"genes: {len(kept)}")

# Creating a design matrix and contrasts.
levels = ["Basal", "LP", "ML"]
design = np.column_stack([(group == g).astype(float) for g in levels] +
                         [(lane == l).astype(float) for l in ["L006", "L008"]])
columns = levels + ["laneL006", "laneL008"]
print(pd.DataFrame(design, columns=columns, index=range(1, 10)).astype(int))
names = ["BasalvsLP", "BasalvsML", "LPvsML"]
contrasts = np.zeros((5, 3))
contrasts[:3] = [[1, 1, 0], [-1, 0, 1], [0, -1, -1]]
print(pd.DataFrame(contrasts.astype(int), index=columns, columns=names))


# Removing heteroscedascity from count data.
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
print(f"voom span {span:.3f}, weights of the first gene: {np.round(weights[0], 2)}")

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
print(f"prior variance {s0:.4f} on {d0:.2f} degrees of freedom")
se = csu * np.sqrt(post)[:, None]
t = ccoef / se
pv = 2 * stats.t.sf(np.abs(t), d0 + d)
fig, axes = plt.subplots(1, 2, figsize=(8, 4))
axes[0].scatter(sx, sy, s=0.5, c="black", linewidths=0)
axes[0].plot(line_x, line_y, color="red", linewidth=0.75)
axes[0].set(title="voom: Mean-variance trend", xlabel="log2( count size + 0.5 )", ylabel="Sqrt( standard deviation )")
axes[1].scatter(E.mean(axis=1), np.sqrt(wsigma), s=0.5, c="black", linewidths=0)
axes[1].axhline(np.sqrt(np.sqrt(s0)), color="blue", linewidth=0.75)
axes[1].set(title="Final model: Mean-variance trend", xlabel="Average log-expression", ylabel="sqrt(sigma)")
fig.tight_layout()
fig.savefig("voom.png", dpi=100)
plt.close(fig)


# Examining the number of DE genes.
def bh(p):
    """Benjamini-Hochberg adjusted p-values."""
    o = np.argsort(p)[::-1]
    adjusted = np.minimum.accumulate(p[o] * len(p) / np.arange(len(p), 0, -1))
    out = np.empty_like(p)
    out[o] = np.minimum(adjusted, 1)
    return out


def decide(t, p):
    return np.column_stack([np.where(bh(p[:, k]) >= 0.05, 0, np.sign(t[:, k])) for k in range(t.shape[1])]).astype(int)


def summary(status):
    return pd.DataFrame({n: [(status[:, k] == s).sum() for s in (-1, 0, 1)] for k, n in enumerate(names)},
                        index=["Down", "NotSig", "Up"])


e_status = decide(t, pv)
print(summary(e_status))
size = np.abs(ccoef)
tp = stats.t.sf((size - 1) / se, d0 + d) + stats.t.sf((size + 1) / se, d0 + d)
tt = np.sign(ccoef) * np.maximum(size - 1, 0) / se
t_status = decide(tt, tp)
print(summary(t_status))
both = np.flatnonzero((t_status[:, 0] != 0) & (t_status[:, 1] != 0))
print(f"DE in both basal comparisons: {len(both)}")
print([symbols.get(g, "NA") for g in kept[both[:20]]])
a_only = int(((t_status[:, 0] != 0) & (t_status[:, 1] == 0)).sum())
b_only = int(((t_status[:, 0] == 0) & (t_status[:, 1] != 0)).sum())
neither = int(((t_status[:, 0] == 0) & (t_status[:, 1] == 0)).sum())
fig, ax = plt.subplots(figsize=(6, 6))
for cx, colour in [(-2 / 3, "turquoise"), (2 / 3, "salmon")]:
    ax.add_patch(plt.Circle((cx, 0), 1, facecolor=colour, alpha=0.06))
    ax.add_patch(plt.Circle((cx, 0), 1, fill=False, edgecolor=colour))
ax.add_patch(plt.Rectangle((-2, -5 / 3), 4, 10 / 3, fill=False))
for x0, label in [(-0.8, "BasalvsLP"), (0.8, "BasalvsML")]:
    ax.text(x0, 1.15, label, ha="center", fontsize=18)
for x0, n in [(-1, a_only), (0, len(both)), (1, b_only)]:
    ax.text(x0, 0, str(n), ha="center", va="center", fontsize=18)
ax.text(1.9, -1.5, str(neither), ha="right", fontsize=18)
ax.set(xlim=(-2.2, 2.2), ylim=(-2.2, 2.2), aspect="equal")
ax.axis("off")
fig.savefig("venn.svg")
plt.close(fig)


# Examining individual DE genes from top to bottom.
def top(k):
    table = pd.DataFrame({"gene": kept, "symbol": [symbols.get(g) for g in kept], "chrom": [chroms.get(g) for g in kept],
                          "logFC": ccoef[:, k], "AveExpr": E.mean(axis=1), "t": tt[:, k], "P_Value": tp[:, k],
                          "adj_P_Val": bh(tp[:, k])})
    return table.sort_values("P_Value", kind="stable")


basal_vs_lp, basal_vs_ml = top(0), top(1)
print(basal_vs_lp.head(6).to_string(index=False))
print(basal_vs_ml.head(6).to_string(index=False))

# Useful graphical representations of differential expression results.
fig, ax = plt.subplots(figsize=(7, 7))
average = E.mean(axis=1)
for s, colour, dot in [(0, "black", 1), (1, "red", 12), (-1, "blue", 12)]:
    chosen = t_status[:, 0] == s
    ax.scatter(average[chosen], ccoef[chosen, 0], s=dot, c=colour, linewidths=0,
               label={0: "NotSig", 1: "Up", -1: "Down"}[s])
ax.set(title="BasalvsLP", xlabel="Average log-expression", ylabel="log-fold-change", xlim=(-8, 13))
ax.legend(loc="upper right")
fig.savefig("md.png", dpi=100)
plt.close(fig)
top_gene = basal_vs_lp["gene"].iloc[0]
row = int(np.flatnonzero(kept == top_gene)[0])
fig, axes = plt.subplots(1, 2, figsize=(9, 4), gridspec_kw={"width_ratios": [3, 2]})
for s, colour in [(0, "grey"), (1, "red"), (-1, "blue")]:
    chosen = t_status[:, 0] == s
    axes[0].scatter(average[chosen], ccoef[chosen, 0], s=3, c=colour, linewidths=0)
axes[0].set(xlabel="Average log-expression", ylabel="log-fold-change")
for g, colour in zip(levels, ["#F8766D", "#00BA38", "#619CFF"]):
    axes[1].scatter(np.full((group == g).sum(), levels.index(g)), lcpm[row, group == g], c=colour)
axes[1].set(title=symbols.get(top_gene), xticks=range(3), xticklabels=levels, xlabel="Group", ylabel="log-CPM")
fig.tight_layout()
fig.savefig("md_glimma.png", dpi=100)
plt.close(fig)

# Draw a heatmap of the top genes.
# Clustered as heatmap.2 clusters: complete linkage of Euclidean distances on the log-CPM, the
# branches turned so the smaller sum of means comes first; the cells as z-scores of each row.
top100 = basal_vs_lp["gene"].iloc[:100].to_numpy()
chosen = np.flatnonzero(np.isin(kept, top100))
m = lcpm[chosen]


def turned(values):
    tree = hierarchy.to_tree(hierarchy.linkage(values, "complete"))

    def walk(node):
        if node.is_leaf():
            return [node.id], values[node.id].mean()
        a, wa = walk(node.left)
        b, wb = walk(node.right)
        return (a + b if wa <= wb else b + a), wa + wb

    return walk(tree)[0]


rows, cols = turned(m), turned(m.T)
zs = (m - m.mean(axis=1, keepdims=True)) / m.std(axis=1, ddof=1, keepdims=True)
limit = np.abs(zs).max()
ramp = LinearSegmentedColormap.from_list("bwr", ["blue", "white", "red"], N=1000)
fig = plt.figure(figsize=(5, 8))
body = fig.add_axes([0.27, 0.17, 0.49, 0.66])
body.imshow(zs[np.ix_(rows[::-1], cols)], aspect="auto", cmap=ramp, vmin=-limit, vmax=limit, interpolation="nearest")
body.set_xticks(range(len(cols)), group[cols], rotation=90)
body.yaxis.tick_right()
body.set_yticks(range(len(rows))[::2], [symbols.get(kept[chosen[r]], "") for r in rows[::-1]][::2], fontsize=6)
top_axes = fig.add_axes([0.27, 0.84, 0.49, 0.15])
hierarchy.dendrogram(hierarchy.linkage(m.T, "complete"), ax=top_axes, color_threshold=0, above_threshold_color="black",
                     no_labels=True)
top_axes.axis("off")
key = fig.add_axes([0.12, 0.93, 0.12, 0.035])
key.imshow(np.linspace(-limit, limit, 100)[None, :], aspect="auto", cmap=ramp, extent=(-limit, limit, 0, 1))
key.set_yticks([])
key.set_title("Color Key", fontsize=9, fontweight="bold")
key.set_xlabel("Row Z-Score", fontsize=8)
key.tick_params(labelsize=7)
fig.savefig("heatmap.svg")
plt.close(fig)


# Save the results.
def tests(k, ts, ps, status=None):
    table = pd.DataFrame({"gene": kept, "symbol": [symbols.get(g) for g in kept], "logFC": ccoef[:, k],
                          "t": ts[:, k], "p_value": ps[:, k], "adj_p_value": bh(ps[:, k])})
    if status is not None:
        table["status"] = status[:, k]
    return table


pd.DataFrame({"gene": kept, "mean": E.mean(axis=1), "sigma": wsigma}).to_csv("genes.csv", index=False)
tests(0, t, pv).to_csv("basal_vs_lp.csv", index=False)
for k, file in enumerate(["treat_basal_vs_lp.csv", "treat_basal_vs_ml.csv", "treat_lp_vs_ml.csv"]):
    tests(k, tt, tp, t_status).to_csv(file, index=False)
pd.DataFrame({"gene": top100, "rank": np.arange(1, 101)}).to_csv("top100.csv", index=False)
