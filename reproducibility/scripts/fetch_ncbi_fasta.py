"""Download the 716 NCBI genomes listed in metadata/accessions_NCBI.csv into NCBI_FASTA/<variant>/<index>_<accession>.fasta.

Needed only for scripts 00 and 01 (QC table and feature re-computation); scripts 02-06 use the shipped CSV feature tables.
Uses NCBI E-utilities (plain HTTPS, no extra packages). Set NCBI_EMAIL (and optionally NCBI_API_KEY) in the environment to be polite to NCBI.
Sequences are fetched by accession.version, so they are the exact records used in the study unless NCBI has withdrawn them.
"""
import os, sys, time, urllib.parse, urllib.request
import pandas as pd
from common import *

URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
acc = pd.read_csv(META / "accessions_NCBI.csv")
DIRS = {v: k for k, v in FASTA_DIR_TO_CODE5.items()}                 # class code -> folder name
todo = []
for r in acc.itertuples():
    out = FASTA / DIRS[r.class_code] / f"{r.file_index}_{r.accession}.fasta"
    if not out.exists():
        todo.append((out, r.accession))
print(f"{len(acc) - len(todo)} files present, {len(todo)} to download")
for i in range(0, len(todo), 20):
    batch = todo[i:i + 20]
    q = {"db": "nuccore", "id": ",".join(a for _, a in batch), "rettype": "fasta", "retmode": "text",
         "tool": "sarscov2-trinucleotide-repro", "email": os.environ.get("NCBI_EMAIL", "")}
    if os.environ.get("NCBI_API_KEY"): q["api_key"] = os.environ["NCBI_API_KEY"]
    for attempt in range(4):
        try:
            txt = urllib.request.urlopen(URL + "?" + urllib.parse.urlencode(q), timeout=120).read().decode()
            break
        except Exception as e:
            print("retry", attempt + 1, e); time.sleep(3 * (attempt + 1))
    else:
        sys.exit("NCBI download failed; run the script again later")
    recs = [r for r in ("\n" + txt).split("\n>") if r.strip()]
    assert len(recs) == len(batch), f"expected {len(batch)} records, got {len(recs)}"
    for (out, a), rec in zip(batch, recs):
        assert rec.split()[0].startswith(a.split(".")[0]), f"unexpected record order near {a}"
        out.parent.mkdir(parents=True, exist_ok=True); out.write_text(">" + rec.strip() + "\n")
    print(f"downloaded {min(i + 20, len(todo))}/{len(todo)}", flush=True); time.sleep(0.4)
print("done ->", FASTA)
