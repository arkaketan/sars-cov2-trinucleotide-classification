"""Recompute the tandem-repeat (TR) features from the NCBI genomes and compare them with the shipped tables.

Needs NCBI_FASTA/ (python scripts/fetch_ncbi_fasta.py). Genomes are matched to table rows by their exact 64-D
overlapping-trinucleotide count vector (the CSVs have no accession column), then the TR vector computed by
code/tandem_repeats.py is compared with the table row.

Outputs (outputs/):
  TR_verification_5class.csv      one line per NCBI genome: matched 5-class row, recomputed vs shipped TR values
  TR_3class_recomputed_rows.csv   the NCBI-derived rows of the 3-class set with their recomputed TR values (the as-shipped
                                  3-class TR table had all-zero values for 399 of 558 rows, see KNOWN_ISSUES.md)
  Combined_3class_TR_filled.csv   3-class TR table with those rows filled in (this is what data/Combined_3class_TR.csv now holds) (same row order as Combined_3class_Codon.csv);
                                  rows that cannot be matched to a genome (GISAID part) keep their shipped values
"""
import sys, importlib.util
from collections import Counter
import numpy as np, pandas as pd
from common import *

spec = importlib.util.spec_from_file_location("tandem_repeats", ROOT / "code" / "tandem_repeats.py")
trm = importlib.util.module_from_spec(spec); spec.loader.exec_module(trm)

c5 = pd.read_csv(DATA / "Combined_5class_Codon.csv"); X5 = c5.drop(columns="Encode").values
t5 = pd.read_csv(DATA / "NCBI_TR_Fixed_Dataset.csv")
c3 = pd.read_csv(DATA / "Combined_3class_Codon.csv"); X3 = c3.drop(columns="Encode").values
_asship = DATA / "Combined_3class_TR_as_shipped.csv"            # original table (kept for provenance); data/Combined_3class_TR.csv is the filled version
t3 = pd.read_csv(_asship if _asship.exists() else DATA / "Combined_3class_TR.csv")
tr3cols = [c for c in t3.columns if c != "Encode"]
t3f = t3.copy()

rows5, rows3 = [], []
for d, code in FASTA_DIR_TO_CODE5.items():
    for f in sorted((FASTA / d).glob("*.fasta"), key=lambda p: int(p.name.split("_")[0])):
        seq = "".join(l.strip() for l in open(f) if not l.startswith(">")).upper()
        cnt = Counter(seq[i:i + 3] for i in range(len(seq) - 2))
        v = np.array([cnt[k] for k in TRINUC], float)
        rec = trm.count_tandem_repeats(seq)
        dist5 = np.abs(X5 - v).sum(1); j = int(dist5.argmin())
        shipped = t5.iloc[j][TR_COLS].astype(int).tolist()
        rows5.append(dict(variant=d.capitalize(), accession=f.stem.split("_", 1)[1], row_in_5class_table=j, table_Encode=int(c5.Encode[j]),
                          exact_trinucleotide_match=bool(dist5[j] == 0),
                          **{"recomputed_" + c: x for c, x in zip(TR_COLS, rec)}, **{"shipped_" + c: x for c, x in zip(TR_COLS, shipped)},
                          tr_match=rec == shipped))
        dist3 = np.abs(X3 - v).sum(1)
        for k in np.where(dist3 == 0)[0]:                      # identical genomes give several identical rows: fill them all
            k = int(k)
            rows3.append(dict(variant=d.capitalize(), accession=f.stem.split("_", 1)[1], row_in_3class_table=k, table_Encode=int(c3.Encode[k]),
                              **{"recomputed_" + c: x for c, x in zip(TR_COLS, rec)}, shipped_values=t3.iloc[k][tr3cols].astype(int).tolist()))
            t3f.loc[k, tr3cols] = rec
v5 = pd.DataFrame(rows5); v5.to_csv(OUT / "TR_verification_5class.csv", index=False)
r3 = pd.DataFrame(rows3); r3.to_csv(OUT / "TR_3class_recomputed_rows.csv", index=False)
t3f.to_csv(OUT / "Combined_3class_TR_filled.csv", index=False)
print("5-class: genomes with an exact trinucleotide match to a table row: %d / %d" % (v5.exact_trinucleotide_match.sum(), len(v5)))
print("5-class: recomputed TR equals the shipped row: %d / %d" % (v5.tr_match.sum(), len(v5)))
print("3-class: genomes matched to rows: %d; all-zero TR rows before: %d, after filling: %d (of %d)" % (
    len(r3), int((t3[tr3cols].sum(1) == 0).sum()), int((t3f[tr3cols].sum(1) == 0).sum()), len(t3)))
