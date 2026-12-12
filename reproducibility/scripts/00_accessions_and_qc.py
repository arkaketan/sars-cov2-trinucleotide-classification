"""Build the NCBI accession table from FASTA file names and run per-genome QC.

Writes metadata/accessions_NCBI.csv (class, index, accession, length, N-fraction, QC flags).
QC flags test the paper's stated filters: length 29,000-31,000 bp and <=5% ambiguous bases.
"""
import pandas as pd
from common import *

rows = []
for d, code in FASTA_DIR_TO_CODE5.items():
    for f in sorted((FASTA / d).glob("*.fasta"), key=lambda p: int(p.name.split("_")[0])):
        seq = "".join(l.strip() for l in open(f) if not l.startswith(">")).upper()
        n = sum(ch not in "ACGT" for ch in seq)
        rows.append(dict(variant=LABELS_5[code], class_code=code, file_index=int(f.name.split("_")[0]),
                         accession=f.stem.split("_", 1)[1], length=len(seq), ambiguous_frac=round(n / len(seq), 5),
                         pass_length_29k_31k=29000 <= len(seq) <= 31000, pass_N_le_5pct=n / len(seq) <= 0.05))
df = pd.DataFrame(rows)
df.to_csv(META / "accessions_NCBI.csv", index=False)
print(df.groupby("variant").agg(n=("accession", "size"), fail_N=("pass_N_le_5pct", lambda s: (~s).sum()),
                                fail_len=("pass_length_29k_31k", lambda s: (~s).sum())))
print("\nTotal:", len(df), "| fail >5% N filter:", int((~df.pass_N_le_5pct).sum()))
