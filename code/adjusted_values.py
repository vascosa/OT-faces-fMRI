"""Covariate-adjusted connectivity per subject, from the CORRECT three-group ANCOVA (raw Age, meanFD).

y_adj = y - b_age*(Age - mean Age) - b_fd*(meanFD - mean meanFD)
so each group's mean of y_adj equals its estimated marginal mean (Table 2), and the
within-group spread is the real between-person variability.  Writes adjusted_values.csv.
"""
import csv
import numpy as np

import os
import pandas as pd
df = pd.read_csv("../participant_data.csv")  # run from the code folder
g = df["Group"].to_numpy(float)
age, fd = df["Age"].to_numpy(float), df["meanFD"].to_numpy(float)
# the 15 panels of Figures 3 and 5 (panels.csv); 3h and 5f are fearful - neutral and happy - neutral
PANELS = ["Fearful_AmygdalaL", "Fearful_SFAL_336018", "Fearful_SFAL_483627", "Fearful_SFAL_397509",
          "Fearful_LBAL_574239", "Fearful_SFAL_241260", "Fearful_SFAL_542139", "FearfulNeutral_LBAR_diff",
          "Fearful_LBAL_166027", "Happy_AmygdalaL", "Happy_LBAR", "Happy_SFAL", "Happy_CMAL",
          "Happy_CMAR", "HappyNeutral_CMAL_diff"]
col = lambda c: df[c].to_numpy(float)
DV = {c: col(c) for c in PANELS if not c.endswith("_diff")}
DV["FearfulNeutral_LBAR_diff"] = col("FearfulNeutral_LBAR_Fearful") - col("FearfulNeutral_LBAR_Neutral")
DV["HappyNeutral_CMAL_diff"] = col("HappyNeutral_CMAL_Happy") - col("HappyNeutral_CMAL_Neutral")
DV = {c: DV[c] for c in PANELS}

X = np.column_stack([(g == k).astype(float) for k in (1.0, 2.0, 3.0)] + [age, fd])
out = {"Group": [int(x) for x in g]}
check = []
for name, y in DV.items():
    b, *_ = np.linalg.lstsq(X, y, rcond=None)
    adj = y - b[3] * (age - age.mean()) - b[4] * (fd - fd.mean())
    out[name] = adj
    # group means of adj must equal the EMMs
    emm = [b[i] + b[3] * age.mean() + b[4] * fd.mean() for i in range(3)]
    check.append(max(abs(adj[g == k].mean() - emm[i]) for i, k in enumerate((1.0, 2.0, 3.0))))
print(f"group means of the adjusted values equal the corrected EMMs: max |diff| = {max(check):.1e}")

with open("adjusted_values.csv", "w", newline="", encoding="utf8") as f:
    w = csv.writer(f)
    keys = list(out)
    w.writerow(keys)
    for i in range(len(g)):
        w.writerow([out[k][i] if k == "Group" else f"{out[k][i]:.6f}" for k in keys])
print("written adjusted_values.csv:", len(g), "subjects x", len(DV), "cluster variables")
