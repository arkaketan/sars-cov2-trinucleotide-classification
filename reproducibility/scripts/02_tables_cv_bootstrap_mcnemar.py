"""Tables 1-3 (10-fold CV), bootstrap 95% CIs (Fig 7) and McNemar tests (Table 4).

Protocol (paper Sec. 2.6-2.7): RF/ET n_estimators=100, GaussianNB, random_state=42,
StandardScaler fitted on training folds only, StratifiedKFold(10, shuffle, 42);
80/20 stratified hold-out (random_state=42) for bootstrap (1000 resamples) and McNemar
(continuity-corrected, Bonferroni alpha=0.05/18).
"""
import json, itertools
import numpy as np, pandas as pd
from scipy.stats import chi2
from sklearn.ensemble import RandomForestClassifier, ExtraTreesClassifier
from sklearn.naive_bayes import GaussianNB
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import StratifiedKFold, cross_validate, train_test_split
from sklearn.metrics import accuracy_score, f1_score, matthews_corrcoef
from common import *

def models():
    return {"Random Forest": RandomForestClassifier(n_estimators=100, random_state=SEED),
            "Naive Bayes": GaussianNB(),
            "Extra Trees": ExtraTreesClassifier(n_estimators=100, random_state=SEED)}

import sys
# The published numbers (Tables 1-3, ml_results_v2.json) reproduce WITHOUT feature scaling,
# although Sec. 2.6 states a StandardScaler was used. Default = no scaler; pass --scale to add it.
USE_SCALER = "--scale" in sys.argv

def mk(clf):
    return make_pipeline(StandardScaler(), clf) if USE_SCALER else clf

data = load_all()
cv = StratifiedKFold(10, shuffle=True, random_state=SEED)
rows, boots, mcn = [], [], []
rng = np.random.default_rng(SEED)
for ds, descs in data.items():
    for desc, (X, y) in descs.items():
        Xtr, Xte, ytr, yte = train_test_split(X, y, test_size=0.2, stratify=y, random_state=SEED)
        preds = {}
        for name, clf in models().items():
            s = cross_validate(mk(clf), X, y, cv=cv,
                               scoring=["accuracy", "f1_macro", "matthews_corrcoef"])
            rows.append(dict(Dataset=ds, Descriptor=desc, Classifier=name,
                             Acc=s["test_accuracy"].mean(), Acc_SD=s["test_accuracy"].std(),
                             F1=s["test_f1_macro"].mean(), F1_SD=s["test_f1_macro"].std(),
                             MCC=s["test_matthews_corrcoef"].mean(),
                             MCC_SD=s["test_matthews_corrcoef"].std()))
            m = mk(clf).fit(Xtr, ytr); p = m.predict(Xte); preds[name] = p
            idx = rng.integers(0, len(yte), (1000, len(yte)))
            a = [accuracy_score(yte[i], p[i]) for i in idx]
            boots.append(dict(Dataset=ds, Descriptor=desc, Classifier=name,
                              Acc_point=accuracy_score(yte, p),
                              CI_lo=np.percentile(a, 2.5), CI_hi=np.percentile(a, 97.5)))
        for a_, b_ in itertools.combinations(preds, 2):
            ca, cb = preds[a_] == yte, preds[b_] == yte
            b01, b10 = int((ca & ~cb).sum()), int((~ca & cb).sum())
            stat = 0.0 if b01 + b10 == 0 else (abs(b01 - b10) - 1) ** 2 / (b01 + b10)
            pv = 1.0 if b01 + b10 == 0 else float(chi2.sf(stat, 1))
            mcn.append(dict(Dataset=ds, Descriptor=desc, A=a_, B=b_, only_A_correct=b01,
                            only_B_correct=b10, p=pv, significant_bonferroni=pv < 0.05 / 18))

cvdf, bdf, mdf = pd.DataFrame(rows), pd.DataFrame(boots), pd.DataFrame(mcn)
cvdf.to_csv(OUT / "Tables1to3_cv.csv", index=False)
bdf.to_csv(OUT / "Table4_bootstrap_ci.csv", index=False)
mdf.to_csv(OUT / "Table5_mcnemar.csv", index=False)
fmt = cvdf.copy()
for c in ("Acc", "F1"):
    fmt[c] = (100 * cvdf[c]).round(1).astype(str) + "% ± " + (100 * cvdf[c + "_SD"]).round(1).astype(str) + "%"
fmt["MCC"] = cvdf.MCC.round(3).astype(str) + " ± " + cvdf.MCC_SD.round(3).astype(str)
fmt[["Dataset", "Descriptor", "Classifier", "Acc", "F1", "MCC"]].to_csv(OUT / "Tables1to3_cv_formatted.csv", index=False)
print(fmt[["Dataset", "Descriptor", "Classifier", "Acc", "F1", "MCC"]].to_string(index=False))
print("\nMcNemar (Bonferroni alpha=%.4f):" % (0.05 / 18)); print(mdf.round(5).to_string(index=False))
