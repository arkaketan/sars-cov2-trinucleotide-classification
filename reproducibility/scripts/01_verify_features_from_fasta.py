"""Recompute 64-D overlapping trinucleotide COUNTS from NCBI_FASTA and compare to the shipped
5-class CSV (data/Combined_5class_Codon.csv). Reports exact / non-exact matches.

Finding at packaging time: the CSV stores raw counts (not frequencies) of valid overlapping
trinucleotides; only 116 of 716 FASTA files reproduce a CSV row exactly (all 8 Mu). See KNOWN_ISSUES.md.
"""
import numpy as np, pandas as pd
from collections import Counter
from common import *

df = pd.read_csv(DATA / "Combined_5class_Codon.csv"); X = df.drop(columns="Encode").values
res = []
for d, code in FASTA_DIR_TO_CODE5.items():
    idx = np.where(df.Encode == code)[0]
    for f in sorted((FASTA / d).glob("*.fasta"), key=lambda p: int(p.name.split("_")[0])):
        s = "".join(l.strip() for l in open(f) if not l.startswith(">")).upper()
        c = Counter(s[i:i + 3] for i in range(len(s) - 2))
        v = np.array([c[k] for k in TRINUC], float)
        dist = np.abs(X[idx] - v).sum(1)
        res.append(dict(variant=LABELS_5[code], file=f.name, min_L1_to_csv_row=dist.min(), exact=dist.min() == 0))
r = pd.DataFrame(res); r.to_csv(OUT / "feature_verification.csv", index=False)
print(r.groupby("variant").exact.agg(["sum", "size"]).rename(columns={"sum": "exact_matches", "size": "files"}))
print("Exact matches overall: %d / %d" % (r.exact.sum(), len(r)))
