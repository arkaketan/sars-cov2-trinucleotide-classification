"""Manuscript v18 Figs 1-5 and 7-10 regenerated from the shipped CSVs (no scaler, RF/ET n=100, seed 42).

Fig1 power-4 polar maps | Fig2 t-SNE + UMAP | Fig3a/b confusion matrices (3-/5-class) | Fig4a/b ROC (3-/5-class)
Fig5 CV accuracy bars | Fig7 feature importance | Fig8 SHAP per class | Fig9 precision-recall | Fig10 calibration
(Fig 6, CpG O/E, comes from 03_cpg_anova.py; Table 7 from 05_proximity_table5.py.)
"""
import warnings; warnings.filterwarnings("ignore")
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from sklearn.ensemble import ExtraTreesClassifier, RandomForestClassifier
from sklearn.naive_bayes import GaussianNB
from sklearn.manifold import TSNE
from sklearn.preprocessing import StandardScaler, label_binarize
from sklearn.model_selection import train_test_split
from sklearn.metrics import (ConfusionMatrixDisplay, roc_curve, auc, precision_recall_curve,
                             average_precision_score)
from sklearn.calibration import calibration_curve
import umap, shap
from common import *

D = load_all()
def split(ds, desc="Trinucleotide"):
    X, y = D[ds][desc]
    return (X, y) + tuple(train_test_split(X, y, test_size=0.2, stratify=y, random_state=SEED))
def lab(ds): return LABELS_5 if ds == "5-class" else LABELS_3

# Fig 1 -- power-4 polar maps (5-class mean frequency profile per variant)
X5, y5 = D["5-class"]["Trinucleotide"]; F5 = X5 / X5.sum(1, keepdims=True)
th = np.linspace(0, 2 * np.pi, 64, endpoint=False); mu_all = F5.mean(0)
fig, axs = plt.subplots(1, 5, subplot_kw={"projection": "polar"}, figsize=(18, 4))
for ax, (c, n) in zip(axs, LABELS_5.items()):
    r = (F5[y5 == c].mean(0) / F5.max()) ** 4
    ax.fill(np.r_[th, th[0]], np.r_[r, r[0]], alpha=.5); ax.set_title(n); ax.set_yticklabels([])
fig.suptitle("Power-4 topological polar maps (reconstruction)"); fig.tight_layout(); fig.savefig(FIG / "Fig1_topo_polar.png", dpi=150); plt.close()

# Fig 2 -- UMAP (bottom) & t-SNE (top), standardised features
fig, axs = plt.subplots(2, 2, figsize=(11, 9))
for j, ds in enumerate(("3-class", "5-class")):
    X, y = D[ds]["Trinucleotide"]; Z = StandardScaler().fit_transform(X)
    emb = {"t-SNE": TSNE(2, perplexity=30, max_iter=500, random_state=SEED).fit_transform(Z),
           "UMAP": umap.UMAP(n_neighbors=15, min_dist=0.1, random_state=SEED).fit_transform(Z)}
    for i, (k, e) in enumerate(emb.items()):
        for c, n in lab(ds).items(): axs[i, j].scatter(*e[y == c].T, s=8, label=n)
        axs[i, j].set_title(f"{k} - {ds}"); axs[i, j].legend(fontsize=7)
fig.tight_layout(); fig.savefig(FIG / "Fig2_tsne_umap.png", dpi=150); plt.close()

PANEL = {"3-class": "a", "5-class": "b"}   # panels (a)/(b) of manuscript v18 Figs 3 and 4
for ds in ("3-class", "5-class"):
    X, y, Xtr, Xte, ytr, yte = split(ds); L = lab(ds); cls = sorted(L)
    clfs = {"Random Forest": RandomForestClassifier(n_estimators=100, random_state=SEED),
            "Naive Bayes": GaussianNB(), "Extra Trees": ExtraTreesClassifier(n_estimators=100, random_state=SEED)}
    for m in clfs.values(): m.fit(Xtr, ytr)
    et = clfs["Extra Trees"]; P = {n: m.predict_proba(Xte) for n, m in clfs.items()}
    # Fig 3 confusion matrix
    fig, ax = plt.subplots(figsize=(5.5, 5)); ConfusionMatrixDisplay.from_estimator(et, Xte, yte, display_labels=[L[c] for c in cls], ax=ax, colorbar=False)
    ax.set_title(f"Extra Trees {ds} trinucleotide (80/20)"); fig.tight_layout(); fig.savefig(FIG / f"Fig3{PANEL[ds]}_confusion_{ds}.png", dpi=150); plt.close()
    # Fig 4 macro-OvR ROC for each classifier + per-class AUC for ET
    Yb = label_binarize(yte, classes=cls); fig, axs = plt.subplots(1, 2, figsize=(11, 4.5))
    for n, p in P.items():
        g = np.linspace(0, 1, 200); tp = np.mean([np.interp(g, *roc_curve(Yb[:, i], p[:, i])[:2]) for i in range(len(cls))], 0)
        axs[0].plot(g, tp, label=f"{n} (macro AUC={auc(g, tp):.3f})")
    for i, c in enumerate(cls):
        f, t, _ = roc_curve(Yb[:, i], P["Extra Trees"][:, i]); axs[1].plot(f, t, label=f"{L[c]} (AUC={auc(f, t):.3f})")
    for a in axs: a.plot([0, 1], [0, 1], "k--", lw=.5); a.legend(fontsize=7); a.set_xlabel("FPR"); a.set_ylabel("TPR")
    fig.suptitle(f"ROC one-vs-rest - {ds}"); fig.tight_layout(); fig.savefig(FIG / f"Fig4{PANEL[ds]}_roc_{ds}.png", dpi=150); plt.close()
    if ds == "5-class":
        # Fig 12 importances (70-D)
        Xc, yc, Xctr, _, yctr, _ = split(ds, "Combined 70-D"); e70 = ExtraTreesClassifier(n_estimators=100, random_state=SEED).fit(Xctr, yctr)
        names = TRINUC + TR_COLS; o = np.argsort(e70.feature_importances_)[::-1][:30]
        pd.Series(e70.feature_importances_, index=names).sort_values(ascending=False).to_csv(OUT / "Fig7_feature_importance.csv")
        fig, ax = plt.subplots(figsize=(8, 7)); ax.barh([names[i] for i in o][::-1], e70.feature_importances_[o][::-1],
                      color=["tab:red" if i >= 64 else "tab:blue" for i in o][::-1]); ax.set_title("ET top-30 importances (70-D)")
        fig.tight_layout(); fig.savefig(FIG / "Fig7_feature_importance.png", dpi=150); plt.close()
        # Fig 13 SHAP per class (trinucleotide-only ET)
        sv = shap.TreeExplainer(et).shap_values(Xte); sv = np.stack(sv, -1) if isinstance(sv, list) else sv
        fig, axs = plt.subplots(1, 5, figsize=(22, 5)); rows = []
        for k, c in enumerate(cls):
            m = np.abs(sv[:, :, k]).mean(0); o = np.argsort(m)[::-1][:15]
            axs[k].barh([TRINUC[i] for i in o][::-1], m[o][::-1]); axs[k].set_title(L[c])
            rows += [dict(variant=L[c], feature=TRINUC[i], mean_abs_shap=m[i]) for i in o]
        pd.DataFrame(rows).to_csv(OUT / "Fig8_shap_top15.csv", index=False); fig.tight_layout(); fig.savefig(FIG / "Fig8_shap.png", dpi=150); plt.close()
        # Fig 14 PR curves, Fig 15 calibration (ET)
        fig, ax = plt.subplots(figsize=(6, 5)); ap = {}
        for i, c in enumerate(cls):
            pr, rc, _ = precision_recall_curve(Yb[:, i], P["Extra Trees"][:, i]); ap[L[c]] = average_precision_score(Yb[:, i], P["Extra Trees"][:, i])
            ax.plot(rc, pr, label=f"{L[c]} (AP={ap[L[c]]:.4f})")
        ax.legend(); ax.set_xlabel("Recall"); ax.set_ylabel("Precision"); fig.tight_layout(); fig.savefig(FIG / "Fig9_pr_curves.png", dpi=150); plt.close()
        pd.Series(ap).to_csv(OUT / "Fig9_average_precision.csv", header=["AP"]); print("Average precision (ET, 80/20):", {k: round(v, 4) for k, v in ap.items()}, "(paper: Mu 0.5833, others >0.98)")
        pt, pp = calibration_curve(Yb.ravel(), P["Extra Trees"].ravel(), n_bins=10)
        fig, ax = plt.subplots(figsize=(5, 5)); ax.plot(pp, pt, "o-"); ax.plot([0, 1], [0, 1], "k--"); ax.set_xlabel("Mean predicted"); ax.set_ylabel("Fraction positive")
        fig.tight_layout(); fig.savefig(FIG / "Fig10_calibration.png", dpi=150); plt.close()
# Fig 6 accuracy bars from Table 1-3 CSV
t = pd.read_csv(OUT / "Tables1to3_cv.csv")
fig, axs = plt.subplots(1, 2, figsize=(13, 4.5), sharey=True)
for ax, ds in zip(axs, ("3-class", "5-class")):
    s = t[t.Dataset == ds].pivot(index="Descriptor", columns="Classifier", values="Acc"); e = t[t.Dataset == ds].pivot(index="Descriptor", columns="Classifier", values="Acc_SD")
    s.plot.bar(yerr=e, ax=ax, rot=0); ax.axhline(1 / len(lab(ds)), ls="--", c="k"); ax.set_title(ds)
fig.tight_layout(); fig.savefig(FIG / "Fig5_accuracy_bars.png", dpi=150); plt.close()
print("figures written to", FIG)
