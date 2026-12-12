# Reproducing "Alignment-Free SARS-CoV-2 Variant Classification Using Overlapping Trinucleotide Frequencies" (manuscript v21)

Everything needed to regenerate the tables and figures of manuscript v21 is in this repository. Table and figure numbers below are those of v21.

## Quick start
```bash
git clone https://github.com/arkaketan/sars-cov2-trinucleotide-classification && cd sars-cov2-trinucleotide-classification
python -m venv .venv && source .venv/bin/activate        # Windows: .venv\Scripts\activate
pip install -r requirements.txt                          # or: conda env create -f environment.yml && conda activate sars-trinuc
python reproducibility/run_all.py                        # 3-10 min, CPU only
```
* Scripts 02-06 need only the CSV feature tables in `data/` (shipped).
* Scripts 00, 01 and 07 (QC table, re-computation of the trinucleotide and tandem-repeat features from raw genomes) need the NCBI FASTA files, which are not stored in the repository.
  `python reproducibility/run_all.py --fetch` (or `python reproducibility/scripts/fetch_ncbi_fasta.py`) downloads the 716 genomes from NCBI by
  accession (needs internet, about 1 minute; set `NCBI_EMAIL` politely). Without the FASTA files `run_all.py` skips 00, 01 and 07 and says so.
* Every script can be run alone from `reproducibility/scripts/`. All randomness uses seed 42.

## Layout
```
data/                     feature tables (inputs of every analysis) + DATA_README.md
accessions/               NCBI accession list (716); GISAID list (not yet recorded, see file)
code/                     original classifier and proximity-predictor scripts (see README.md)
reproducibility/
  run_all.py              runs everything
  scripts/                00-07 numbered scripts, fetch_ncbi_fasta.py, common.py
  metadata/               accessions_NCBI.csv (accession, length, % ambiguous bases, QC flags)
  outputs/freq/           MANUSCRIPT v21 RESULTS: frequency-normalised features (tables .csv, figures/*.png)
  outputs/                raw-count run (features exactly as stored in the CSVs): reproduces the older v17 numbers except the three-class tandem-repeat/combined rows (see KNOWN_ISSUES.md, item 2)
  KNOWN_ISSUES.md        discrepancies found while packaging  <-- read first
```

## Two feature representations (important)
The CSVs hold **counts** of valid overlapping trinucleotides. `outputs/freq/` divides each row by its sum (frequencies, as described in the Methods);
this is the primary result of v21. `outputs/` uses the counts as stored and reproduces the earlier manuscript. Raw counts confound genome length and
ambiguous-base content: the total count alone gives 52 % five-class accuracy, and Naive Bayes reaches 33.8 % on counts versus 93.0 % on frequencies.
Scripts 02, 04 and 05 accept `--freq`; `run_all.py` runs both passes.

## Manuscript item -> script -> output (all under `reproducibility/outputs/freq/` unless noted)
| v21 item | Script | Output |
|---|---|---|
| Sec. 2.1 accessions, genome QC | `00_accessions_and_qc.py` | `metadata/accessions_NCBI.csv` |
| Sec. 2.2 feature check from raw genomes | `01_verify_features_from_fasta.py` | `outputs/feature_verification.csv` |
| Sec. 2.4 tandem-repeat features (verification and 3-class fill) | `07_recompute_tr.py` | `outputs/TR_verification_5class.csv`, `outputs/TR_3class_recomputed_rows.csv`, `outputs/Combined_3class_TR_filled.csv` |
| Tables 1-3 (10-fold CV) | `02_tables_cv_bootstrap_mcnemar.py --freq` | `Tables1to3_cv.csv`, `Tables1to3_cv_formatted.csv` |
| Table 4 (hold-out accuracy, bootstrap 95 % CI) | same | `Table4_bootstrap_ci.csv` |
| Table 5 (McNemar, Bonferroni 0.05/18) | same | `Table5_mcnemar.csv` |
| Table 6 (CpG O/E, ANOVA, Welch t-tests) | `03_cpg_anova.py` | `outputs/Table6_cpg_oe_per_genome.csv`, `outputs/Table6_cpg_pairwise_ttests.csv` (console: ANOVA) |
| Table 7 (proximity framework) | `05_proximity_table5.py --freq` [`--exclude-query`] | `Table7_proximity.csv` (in-sample), `Table7_proximity_excl_query.csv` (held-out) |
| Fig. 1 power-4 polar maps | `04_figures.py --freq` | `figures/Fig1_topo_polar.png` |
| Fig. 2 t-SNE / UMAP | same | `figures/Fig2_tsne_umap.png` |
| Fig. 3 (a) 3-class, (b) 5-class confusion matrices | same | `figures/Fig3a_confusion_3-class.png`, `Fig3b_confusion_5-class.png` |
| Fig. 4 (a) 3-class, (b) 5-class ROC | same | `figures/Fig4a_roc_3-class.png`, `Fig4b_roc_5-class.png` |
| Fig. 5 CV accuracy bars | same | `figures/Fig5_accuracy_bars.png` |
| Fig. 6 CpG O/E per variant | `03_cpg_anova.py` | `figures/Fig6_cpg_oe.png` (same image in `outputs/figures/`) |
| Fig. 7 top-30 feature importances | `04_figures.py --freq` | `figures/Fig7_feature_importance.png`, `Fig7_feature_importance.csv` |
| Fig. 8 SHAP per class | same | `figures/Fig8_shap.png`, `Fig8_shap_top15.csv` |
| Fig. 9 precision-recall | same | `figures/Fig9_pr_curves.png`, `Fig9_average_precision.csv` |
| Fig. 10 calibration | same | `figures/Fig10_calibration.png` |
| Comparison with the older published numbers | `06_compare_to_paper.py` | `outputs/comparison_to_paper.csv` |

Figure styling is regenerated and differs from the figures printed in the earlier (v17) manuscript.

## Verification
The whole pipeline was run in a clean virtual environment from a fresh clone (Python 3.13, the pinned versions in `requirements.txt`, Linux, 2 CPU cores, about 3 minutes).
The regenerated tables match the shipped ones value for value, the 716 genomes downloaded from NCBI give a QC table identical to `metadata/accessions_NCBI.csv`,
and the code in `code/` runs (`--train`, `--demo`). Package versions used originally: Python 3.10, scikit-learn 1.7.2, see `requirements.txt`.

## Data availability notes
* NCBI: 716 genomes, `accessions/NCBI_accessions.txt` and `metadata/accessions_NCBI.csv`.
* GISAID: 150 of the 558 three-class genomes (50 each of Delta, Mu and Omicron) have no recorded accession; their EPI_ISL list is to be added by the authors; the other 408 are the NCBI genomes of the five-class set (`accessions/GISAID_EPI_ISL_accessions.txt`).
  Sequences must not be redistributed (GISAID Data Access Agreement), so the three-class results are reproducible from the feature tables only.
* The tandem-repeat features are recomputed from the genomes by `code/tandem_repeats.py` (script `07_recompute_tr.py`): all 716 five-class rows are reproduced exactly (`outputs/TR_verification_5class.csv`). The three-class table shipped with the original data was blank or invalid for most rows and was filled from the genomes (`outputs/TR_3class_recomputed_rows.csv`); the original is kept as `data/Combined_3class_TR_as_shipped.csv`.
