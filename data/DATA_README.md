# Dataset Notes

## Files

| File | Rows | Columns | Description |
|------|------|---------|-------------|
| `Combined_5class_Codon.csv` | 716 | 65 | five-class set: 64 overlapping-trinucleotide **counts** (columns `0`..`63`) + `Encode` |
| `NCBI_TR_Fixed_Dataset.csv` | 716 | 7 | five-class set: 6 tandem-repeat counts (`mono`..`hex`) + `Encode`; same row order as the file above |
| `Combined_3class_Codon.csv` | 558 | 65 | three-class set (Delta 250, Mu 58, Omicron 250): trinucleotide counts + `Encode` |
| `Combined_3class_TR.csv` | 558 | 7 | three-class set: tandem-repeat counts + `Encode` (filled from the genomes, see below) |
| `Combined_3class_TR_as_shipped.csv` | 558 | 7 | the three-class tandem-repeat table exactly as originally supplied (399 of 558 rows all zero; kept for provenance only, not used) |

Rows of the codon and TR files correspond one-to-one. (Earlier working folders also contained all-zero placeholder TR tables; they are not included.)

## Class encoding

| Encode | five-class | sequences | three-class |
|---|---|---|---|
| 1 | Delta (B.1.617.2) | 200 | Delta (250) |
| 2 | Mu (B.1.621)      | 8   | Mu (58) |
| 3 | Omicron (BA.1)    | 200 | Omicron (250) |
| 4 | Alpha (B.1.1.7)   | 200 | - |
| 5 | Beta (B.1.351)    | 108 | - |

Codes 1-3 mean the same in both sets. (Releases before v1.1.0 of this repository listed 1 = Alpha, 3 = Delta, 4 = Omicron for the five-class set; that was wrong. The mapping above was verified by matching every genome to its row and by checking variant-defining spike mutations in the sequences of each folder.)

## Feature extraction

Trinucleotide features: sliding window of length 3, step 1, over the complete genome, no reading-frame annotation; windows containing a base other than A/C/G/T are skipped.
Each of the 64 trinucleotides {A,C,G,T}^3 is counted; column order AAA, AAC, AAG, ... TTT. **The CSV files store the counts**; the manuscript analysis (v21) divides each row by its sum
(`reproducibility/scripts/common.py`, flag `--freq`). Row sums are 17,726-30,126.

Tandem-repeat features (`code/tandem_repeats.py`): for each unit length k = 1..6, the number of **distinct unit strings** that occur at least once as a tandem repeat, i.e. as a run of an identical k-mer repeated back-to-back with at least 6 copies for k = 1 and at least 3 copies for k = 2..6. The scan is a non-overlapping regular-expression search `(.{k})\1{n-1,}` over the upper-case sequence; every character, including N and IUPAC codes, counts as a symbol, and the unit need not be primitive. The original script had not been retained; this rule was recovered by testing candidates against the table and reproduces **all 716 rows of `NCBI_TR_Fixed_Dataset.csv` exactly** (`reproducibility/scripts/07_recompute_tr.py` -> `outputs/TR_verification_5class.csv`). Other thresholds, copy-count totals and an overlapping scan give fewer matches.

The shipped three-class TR table was defective: 399 of its 558 rows were all zero and 9 more were invalid. Its 150 GISAID-derived rows (50 each of Delta, Mu, Omicron) hold plausible values consistent with the rule above and are kept; the 408 rows that are NCBI genomes were recomputed from the genomes. `Combined_3class_TR.csv` is this filled table (no all-zero rows); the original is `Combined_3class_TR_as_shipped.csv`.

## Provenance

* Five-class set: 716 NCBI Nucleotide complete genomes (retrieved May 2025). Accessions: `../accessions/NCBI_accessions.txt`; QC (length, ambiguous bases): `../reproducibility/metadata/accessions_NCBI.csv`;
  download: `python reproducibility/scripts/fetch_ncbi_fasta.py`. 83 genomes have more than 5 % ambiguous bases. **All 716 genomes reproduce their row of `Combined_5class_Codon.csv` and of `NCBI_TR_Fixed_Dataset.csv` exactly** when the features are recomputed from the NCBI records (`reproducibility/scripts/01_verify_features_from_fasta.py`, `07_recompute_tr.py`), once the class codes above are used. (Earlier releases reported that only 116 of 716 matched; that came from the wrong class mapping.)
* Three-class set (558 rows): 408 rows are NCBI genomes of the five-class set (200 Delta, 8 Mu, 200 Omicron; matched by identical trinucleotide vectors). The other 150 rows (50 each of Delta, Mu and Omicron) are GISAID-derived according to the earlier manuscript; their sources are not recorded in the repository and will be added to
  `../accessions/GISAID_EPI_ISL_accessions.txt`. GISAID sequences must not be redistributed (GISAID Data Access Agreement).

## Reproducing from raw sequences

```bash
python reproducibility/scripts/fetch_ncbi_fasta.py                 # NCBI_FASTA/<variant>/<index>_<accession>.fasta
python reproducibility/scripts/00_accessions_and_qc.py
python reproducibility/scripts/01_verify_features_from_fasta.py
python reproducibility/scripts/07_recompute_tr.py
```
