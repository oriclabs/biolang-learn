"""The same questions with NumPy and pandas, written by us."""
import numpy as np
import pandas as pd

# Find two answers to one question.
equations = np.array([[1, 0, 1], [0, 1, -1], [1, 1, 0]])
for x in ([1, 1, 0], [0, 2, 1]):
    print("a, b, c =", *x, "gives", *(equations @ x))
print(f"columns 3, rank {np.linalg.matrix_rank(equations)}")

# See a design where sex and treatment are mixed up.
terms = ["Sex", "A", "B", "C", "D"]
treatments = np.repeat(np.eye(4, dtype=int), 2, axis=0)
mixed = np.column_stack([[0, 0, 0, 0, 1, 1, 1, 1], treatments])
print(f"mixed up: columns {mixed.shape[1]}, rank {np.linalg.matrix_rank(mixed)}")
print("sex equals C + D:", (mixed[:, 0] == mixed[:, 3] + mixed[:, 4]).all())

# Mix the sexes within each treatment.
balanced = np.column_stack([[0, 1, 0, 1, 0, 1, 0, 1], treatments])
print(f"balanced: columns {balanced.shape[1]}, rank {np.linalg.matrix_rank(balanced)}")

# Watch the model fail, and work.
truth = np.array([2, 10, 11, 12, 13])
noise = np.array([-0.3, 0.1, -0.4, 0.8, 0.2, -0.4, 0.2, 0.4])
y = mixed @ truth + noise
bad = np.linalg.lstsq(mixed, y)[0]
print("mixed up: NumPy picks one answer of many,", *[f"{t} {b:.2f}" for t, b in zip(terms, bad)])
good = np.linalg.lstsq(balanced, balanced @ truth + noise)[0]
print("balanced:", *[f"{t} {b:.2f}" for t, b in zip(terms, good)])

# Two answers that fit equally well.
means = y.reshape(4, 2).mean(axis=1)
rows = []
for sex in (0, 2, 100):
    effects = np.array([sex, means[0], means[1], means[2] - sex, means[3] - sex])
    rows.append([*effects, ((y - mixed @ effects) ** 2).sum()])
    print(f"sex effect {sex}: C {effects[3]:.2f}, D {effects[4]:.2f}, residual sum of squares {rows[-1][-1]:.4f}")

# Save the results.
pd.DataFrame([(name, d.shape[1], np.linalg.matrix_rank(d)) for name, d in (("three equations", equations), ("mixed up", mixed), ("balanced", balanced))], columns=["design", "columns", "rank"]).to_csv("ranks.csv", index=False)
pd.DataFrame({"term": terms, "truth": truth, "estimate": good}).to_csv("balanced.csv", index=False)
pd.DataFrame(rows, columns=["sex", "A", "B", "C", "D", "residual_ss"]).astype({"sex": int}).to_csv("answers.csv", index=False)
print("saved ranks.csv balanced.csv answers.csv")
