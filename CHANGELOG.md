# Changelog

## v1.1.0 - corrections (2026-12)
* **Class labels corrected.** Five-class `Encode` codes are 1 = Delta, 2 = Mu, 3 = Omicron, 4 = Alpha, 5 = Beta (v1.0.0 listed 1 = Alpha, 3 = Delta, 4 = Omicron). Per-variant outputs (SHAP, average precision, CpG O/E, confusion matrices, proximity tables, figures) were regenerated; headline accuracies are unchanged.
* **Tandem-repeat method recovered.** New `code/tandem_repeats.py` (distinct repeated units; at least 6 copies for k = 1, at least 3 for k = 2-6) reproduces all 716 rows of `NCBI_TR_Fixed_Dataset.csv`; `variant_proximity_predictor.py` uses it and the unreliable-TR warning was removed.
* **Three-class TR table rebuilt.** The shipped table had 399 all-zero rows and 9 invalid rows; `data/Combined_3class_TR.csv` is now filled from the genomes (original kept as `Combined_3class_TR_as_shipped.csv`). 3-class TR and combined results changed (see KNOWN_ISSUES items 2, 21).
* New `reproducibility/scripts/07_recompute_tr.py`; `run_all.py` runs it when the FASTA files are present. Retracted the earlier claims that only 116/716 genomes match the CSVs and that the TR features cannot be recomputed. 408 of 558 three-class rows are NCBI genomes; 150 GISAID-derived rows remain without recorded IDs.
* Documentation synchronised with manuscript v21.

## v1.0.0 - reproducibility release (2026-12)
* `reproducibility/`: numbered scripts 00-06, NCBI genome downloader, pinned requirements, accession and QC table, generated tables and figures (frequency-normalised run = manuscript v18/v19, raw-count run = earlier numbers), known-issues list.
* Output files follow the manuscript numbering (`Table1..7`, `Fig1..10`).
* `code/`: `variant_proximity_predictor.py` was truncated and never called `main()` - fixed; its FASTA feature extraction counts overlapping trinucleotides (as in the training data).
  `COVID19_Classifier_Fixed.py` points to `data/`. `--predict` carries a warning about the unconfirmed tandem-repeat method.
* Data: `data/` holds the four feature tables (counts, not frequencies) with DATA_README; full NCBI accession list. Tandem-repeat tables were shipped as-is (script not retained at the time; recovered in v1.1.0).
* Root `requirements.txt` pinned; root `environment.yml` added.
* Open items (author input): GISAID EPI_ISL list / sources of 550 three-class genomes (see `reproducibility/KNOWN_ISSUES.md`).
