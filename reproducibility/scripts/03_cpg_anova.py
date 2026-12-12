"""CpG observed/expected ratio, one-way ANOVA and Bonferroni pairwise t-tests (Sec. 2.3 / 3.9; manuscript v18 Table 6 and Fig. 6)."""
import itertools, numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy import stats
from common import *

y, X = None, None
d = pd.read_csv(DATA / "Combined_5class_Codon.csv"); y = d.Encode.values; X = d.drop(columns="Encode").values
F = X / X.sum(1, keepdims=True)                       # frequencies
ix = {k: i for i, k in enumerate(TRINUC)}
# f(CG): CG at trinucleotide positions 1-2 (CGx) and 2-3 (xCG), averaged -> dinucleotide frequency estimate
obs = (F[:, [ix[k] for k in TRINUC if k[:2] == "CG"]].sum(1) + F[:, [ix[k] for k in TRINUC if k[1:] == "CG"]].sum(1)) / 2
base = lambda b: sum(F[:, ix[k]] * k.count(b) for k in TRINUC) / 3     # single-base freq from trinucleotide marginals
oe = obs / (base("C") * base("G"))
df = pd.DataFrame({"variant": [LABELS_5[c] for c in y], "oe": oe}); df.to_csv(OUT / "Table6_cpg_oe_per_genome.csv", index=False)
groups = {v: g.oe.values for v, g in df.groupby("variant")}
Fv, p = stats.f_oneway(*groups.values())
print("ANOVA F=%.2f p=%.3g (v17 reported F=14.19, p=3.82e-11, not reproducible)" % (Fv, p))
print(df.groupby("variant").oe.agg(["mean", "std", "min", "max"]).round(4))
pw = []
for a, b in itertools.combinations(sorted(groups), 2):
    t, pv = stats.ttest_ind(groups[a], groups[b], equal_var=False)
    pw.append(dict(A=a, B=b, t=t, p=pv, significant_alpha_0_005=pv < 0.005))
pd.DataFrame(pw).to_csv(OUT / "Table6_cpg_pairwise_ttests.csv", index=False); print(pd.DataFrame(pw).round(5).to_string(index=False))
fig, ax = plt.subplots(figsize=(7, 4)); order = sorted(groups)
try: ax.boxplot([groups[v] for v in order], tick_labels=order)   # matplotlib >= 3.9
except TypeError: ax.boxplot([groups[v] for v in order], labels=order)
ax.axhline(1, ls="--", c="gray"); ax.set_ylabel("CpG O/E")
ax.set_title("CpG O/E per variant (5-class, n=716)"); fig.tight_layout()
for d in (ROOT / "reproducibility" / "outputs" / "figures", ROOT / "reproducibility" / "outputs" / "freq" / "figures"):
    d.mkdir(parents=True, exist_ok=True); fig.savefig(d / "Fig6_cpg_oe.png", dpi=150)   # CpG O/E uses frequencies only, so one figure serves both runs
