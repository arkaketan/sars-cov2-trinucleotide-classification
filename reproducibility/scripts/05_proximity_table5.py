"""Table 5: held-out (last genome per class) proximity validation -- Sec. 2.8 / 3.10.

Procedure from the paper: train on all 716 sequences (70-D features, standardised),
Mahalanobis distance with ridge lambda=1e-6, Ledoit-Wolf for Mu, Ensemble p = mean(RF,ET) predict_proba,
IsolationForest(contamination=.05, n_estimators=200). The shipped variant_proximity_predictor.py uses
n_estimators=300 and trains RF/ET on an 80/20 split; here the paper's wording (n=100) is used and the
query sequence is *included* in the fit (as the paper states 'trained on all 716'), which is why novelty scores are
compared informally. Both choices are exposed as flags below.
"""
import sys, numpy as np, pandas as pd
from sklearn.ensemble import RandomForestClassifier, ExtraTreesClassifier, IsolationForest
from sklearn.preprocessing import StandardScaler
from sklearn.covariance import LedoitWolf
from scipy.spatial.distance import mahalanobis
from common import *

EXCLUDE_QUERY = "--exclude-query" in sys.argv
y5 = load_all()["5-class"]["Combined 70-D"]; X, y = y5
last = {c: np.where(y == c)[0][-1] for c in LABELS_5}
rows = []
for c, i in last.items():
    keep = np.ones(len(y), bool)
    if EXCLUDE_QUERY: keep[i] = False
    sc = StandardScaler().fit(X[keep]); Z = sc.transform(X[keep]); q = sc.transform(X[[i]])[0]; yt = y[keep]
    rf = RandomForestClassifier(n_estimators=100, random_state=SEED).fit(Z, yt)
    et = ExtraTreesClassifier(n_estimators=100, random_state=SEED).fit(Z, yt)
    p = (rf.predict_proba([q])[0] + et.predict_proba([q])[0]) / 2
    iso = IsolationForest(contamination=0.05, n_estimators=200, random_state=SEED).fit(Z)
    d, d_lw = {}, {}
    for k in LABELS_5:
        Zk = Z[yt == k]; mu = Zk.mean(0); cov = np.cov(Zk, rowvar=False) + 1e-6 * np.eye(Z.shape[1])
        d[k] = mahalanobis(q, mu, np.linalg.pinv(cov))
        if k == 2: d_lw[k] = mahalanobis(q, mu, np.linalg.pinv(LedoitWolf().fit(Zk).covariance_))
        if k == 2: alpha_lw = LedoitWolf().fit(Zk).shrinkage_
    top = int(np.argmax(p)) + 1; srt = sorted(d.values())
    rows.append(dict(True_variant=LABELS_5[c], Top_match=LABELS_5[sorted(LABELS_5)[np.argmax(p)]], Ensemble_p=round(p.max(), 3),
                     Mahal_to_true_class=round(d[c], 2), LedoitWolf_Mu=round(d_lw[2], 1) if c == 2 else "",
                     Novelty_score=round(float(iso.decision_function([q])[0]), 3), Ratio_d2_over_d1=round(srt[1] / srt[0], 2),
                     Recombinant_flag=srt[1] / srt[0] < 1.40))
t = pd.DataFrame(rows); t.to_csv(OUT / ("Table7_proximity" + ("_excl_query" if EXCLUDE_QUERY else "") + ".csv"), index=False)
print(t.to_string(index=False)); print("Mu Ledoit-Wolf shrinkage alpha = %.3f (paper 0.617)" % alpha_lw)
print("Paper Table 5: Alpha .855/12.87/-0.001; Mu .848/2.47 (LW 83.6)/-0.246; Delta .975/5.87/+0.146; Omicron .983/8.32/+0.114; Beta .892/9.39/+0.154")
