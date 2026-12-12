"""Compare reproduced Tables 1-3 accuracy (mean %) against the v17 manuscript. Writes outputs/comparison_to_paper.csv."""
import pandas as pd
from common import *
P = {  # (dataset, descriptor, classifier): paper accuracy %
("3-class","Trinucleotide","Random Forest"):97.5,("3-class","Trinucleotide","Naive Bayes"):58.8,("3-class","Trinucleotide","Extra Trees"):98.4,
("5-class","Trinucleotide","Random Forest"):94.6,("5-class","Trinucleotide","Naive Bayes"):33.8,("5-class","Trinucleotide","Extra Trees"):94.6,
("3-class","Tandem repeat","Random Forest"):56.4,("3-class","Tandem repeat","Naive Bayes"):47.3,("3-class","Tandem repeat","Extra Trees"):55.7,
("5-class","Tandem repeat","Random Forest"):38.4,("5-class","Tandem repeat","Naive Bayes"):31.3,("5-class","Tandem repeat","Extra Trees"):38.6,
("3-class","Combined 70-D","Random Forest"):97.3,("3-class","Combined 70-D","Naive Bayes"):62.0,("3-class","Combined 70-D","Extra Trees"):97.1,
("5-class","Combined 70-D","Random Forest"):93.6,("5-class","Combined 70-D","Naive Bayes"):35.8,("5-class","Combined 70-D","Extra Trees"):94.1}
t = pd.read_csv(OUT / "Tables1to3_cv.csv")
t["reproduced_%"] = (100 * t.Acc).round(1)
t["paper_%"] = [P[(a, b, c)] for a, b, c in zip(t.Dataset, t.Descriptor, t.Classifier)]
t["diff"] = (t["reproduced_%"] - t["paper_%"]).round(1); t["match_within_0.2"] = t["diff"].abs() <= 0.2
t[["Dataset","Descriptor","Classifier","reproduced_%","paper_%","diff","match_within_0.2"]].to_csv(OUT / "comparison_to_paper.csv", index=False)
print(t[["Dataset","Descriptor","Classifier","reproduced_%","paper_%","diff","match_within_0.2"]].to_string(index=False))
print("\nMatching rows: %d / %d" % (t["match_within_0.2"].sum(), len(t)))
