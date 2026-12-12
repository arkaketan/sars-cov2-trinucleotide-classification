# Known issues found while packaging

Sections A and B were written against manuscript v17 and use **v17** figure/table numbers; section C and the output file names use the **v18** numbering
(map: `README_REPRODUCE.md`). Paths such as `outputs/...` refer to `reproducibility/outputs/`.

Please read before submission. Items marked **[action]** need a decision/fix by the authors; the scripts in this
package do not hide them.

## A. What reproduces
| Result | Status |
|---|---|
| Table 1 (all 6 rows), 5-class Tables 2 and 3 | Reproduced to 0.1 pp (see `outputs/comparison_to_paper.csv`) |
| Mu average precision 0.5833 (Fig. 14) | Reproduced exactly |
| Table 5 Mahalanobis distances and novelty scores | Reproduced exactly - but see B4 |
| SHAP: CpG trinucleotides (CCG/GCG/CGG) dominant | Partly: top-3 contain CCG/GCG/CGG for Alpha, Delta, Omicron, Beta; not for Mu (`outputs/Fig8_shap_top15.csv`) |

## B. What does NOT reproduce / is inconsistent
1. **StandardScaler (Sec. 2.6).** Most published CV numbers (all of Table 1) are reproduced only *without* scaling; with the scaler,
   3-class RF becomes 97.3 % instead of 97.5 % and 5-class combined RF 94.0 % instead of 93.6 %. (One cell, 3-class combined RF 97.3 %, matches the scaled run instead,
   so the tables may mix both settings.) **[action]** Either remove the sentence
   or re-run with scaling and update the tables. `02_...py` defaults to no scaler; `--scale` enables it.
2. **3-class tandem-repeat and combined results (Tables 2-3).** **[resolved in v1.1.0]** The original three-class TR table was defective (399 of 558 rows all zero, 9 invalid), which is why 4 of 18 cells
   differed from the published ones. The table was rebuilt from the genomes (see item 18) and the cells now read: 3-class TR RF 61.6 / NB 46.2 / ET 60.7 and 3-class combined RF 98.2 / NB 93.5 / ET 97.8 (frequencies)
   (`outputs/comparison_to_paper.csv` compares the raw-count run with the old published values; the differing rows are exactly these).
3. **Raw sequences versus the feature CSVs.** **[resolved in v1.1.0]** Earlier releases stated that only 116/716 FASTA files reproduced a row of `Combined_5class_Codon.csv`. That was an error caused by a wrong class-code mapping
   (see item 20). With the correct mapping all 716 genomes reproduce their trinucleotide row and their TR row exactly (`01_verify_features_from_fasta.py`, `07_recompute_tr.py`). The CSVs contain **raw counts** of valid
   overlapping trinucleotides (not frequencies as written in Sec. 2.2.1; row sums range 17,726-30,126); this is stated in the manuscript.
4. **Table 5 is not a held-out test.** The paper's distances (12.87, 2.47, 5.87, 8.32, 9.39) and novelty scores are reproduced
   only when the query genome is *included* in the scaler, centroids, covariances and Isolation Forest. With the query
   excluded (`python 05_proximity_table5.py --exclude-query`) Mu is assigned to Alpha, the Delta query's p drops to 0.37, Beta's to 0.45,
   and Delta/Mu/Beta are flagged recombinant-like (d2/d1 about 1) (raw-count run, corrected class names). The Mu Ledoit-Wolf value 83.6 is reproduced approximately only
   in the excluded-query run (87.5). **[action]** rewrite Sec. 3.10 / Table 5 as an in-sample demonstration, or redo it properly.
5. **CpG O/E (Fig. 8).** Using the Methods formula on the shipped data gives F = 42.9, p = 2.8e-32, not F = 14.19, p = 3.8e-11,
   and mean "O/E" of about 0.10 (a true dinucleotide O/E is about 0.41). All variants are < 1 as claimed, but the statistic differs.
6. **Average precision.** Mu 0.5833 matches, but the text says all majority classes have AP > 0.98; here ET gives
   Omicron 0.977 and Beta 0.917 (single 80/20 split).
7. **Genome QC claims.** 83 of 716 genomes (Alpha 14, Beta 9, Delta 13, Mu 1, Omicron 46) have > 5 % ambiguous bases, although
   Sec. 2.2.1 says such sequences were excluded. All pass the 29-31 kb length filter. See `metadata/accessions_NCBI.csv`.
8. **CD-HIT deduplication and date-based split (Sec. 2.1.1) are not implemented anywhere.** Counts equal the downloaded counts,
   18 feature rows are exact duplicates, and every split in the code is a random stratified split. **[action]** remove the claims or
   provide the commands, cluster reports and collection dates.
9. **3-class sequences.** **[largely resolved in v1.1.0]** 408 of the 558 three-class rows are the NCBI genomes of the five-class set (200 Delta, 8 Mu, 200 Omicron; identical trinucleotide vectors). Only 150 rows
   (50 each of Delta, Mu, Omicron; rows 0-149) have no recorded source (GISAID according to the earlier manuscript). **[action]** add their EPI_ISL IDs (identifiers may be shared with registered users).
10. **Tandem-repeat method (see also 18).** **[resolved in v1.1.0]** The method was recovered (distinct repeated units; at least 6 copies for k = 1, at least 3 for k = 2-6; non-overlapping regex scan) and reproduces all 716 table rows
    (`code/tandem_repeats.py`). `NCBI_TR_Dataset.csv` and `Combined_5class_TR.csv` of earlier working folders were all-zero files and are not shipped (use `NCBI_TR_Fixed_Dataset.csv`).
11. **Sec. 2.8:** the shipped predictor uses 300 trees and 80/20 training, the paper says 100 trees and all 716.
    **[fixed in this release]** `code/variant_proximity_predictor.py` (a) ended in the middle of a statement and never called `main()`, so the documented
    commands (`--train`, `--demo`, `--predict`) did nothing; (b) counted non-overlapping frame-0 codons from FASTA, which does not produce the CSV features.
    It now calls `main()`, counts overlapping trinucleotides, and the truncated tail of `generate_manuscript_figures()` (ROC, CpG, Ledoit-Wolf note) was removed;
    those outputs come from `reproducibility/scripts/04`, `03` and `05`. **[resolved in v1.1.0]** its tandem-repeat counter now uses `code/tandem_repeats.py`, which reproduces the training TR table, so `--predict` is consistent with the training data.
12. **Repository mismatch.** An earlier repository state described the 3-class set as Alpha/Delta/Omicron, listed old numbers and carried placeholder files.
    **[fixed]** README, data notes, accession lists and layout are synchronised with the data actually shipped.
13. **Not reproducible here:** exact styling of the original figures (regenerated, styling differs), the v17 Fig. 11 workflow diagram (a drawing, not data), and Table 4 as printed (the page text lists no p-values; `outputs/Table5_mcnemar.csv` is the recomputation).

## C. Added after the v18 rewrite
14. **Raw counts vs frequencies.** The shipped CSVs hold counts; on frequencies NB rises from 33.8 % to 93.0 % (5-class), ET from 94.6 % to 97.1 %,
    Mu average precision from 0.583 to 1.000 (2 Mu test genomes), and the NB-vs-tree McNemar differences stop being significant after Bonferroni.
    Calibration: ET is under-confident (not over-confident) in this data. v18 uses frequencies as the primary result (`outputs/freq/`).
15. **CpG O/E** in v18 is the dinucleotide-based estimate (about 0.41), F = 42.9, p = 2.8e-32; differences < 1.5 % relative.
16. **SHAP** (frequencies): GCG, CCG, GTC, GGG, CCT are the top five; CGG ranks 8th - the "CCG, GCG, CGG top three" claim holds only partly.
17. **Provenance of the 150 non-NCBI three-class genomes.** See item 9. No accession or source is recorded for them (`accessions/GISAID_EPI_ISL_accessions.txt` documents this). **[action]** add the EPI_ISL list.
18. **Tandem-repeat features.** **[resolved in v1.1.0]** They can be recomputed: `07_recompute_tr.py` verifies 716/716 five-class rows and fills the defective three-class table (`data/Combined_3class_TR.csv`;
    the original is kept as `data/Combined_3class_TR_as_shipped.csv`). The earlier statement that they could not be recomputed was wrong.
19. **Not independent of genome identity.** Splits are random and stratified; duplicates (18 identical feature rows) and near-identical genomes can sit in both train and test folds,
    so accuracies are internal estimates (see also item 8).

## D. Corrections in v1.1.0
20. **Class labels of the five-class set were mislabelled in v1.0.0 and earlier.** The Encode codes are 1 = Delta, 2 = Mu, 3 = Omicron, 4 = Alpha, 5 = Beta (v1.0.0 used 1 = Alpha, 3 = Delta, 4 = Omicron). The numbers of
    every analysis are unchanged, but the names attached to the codes 1, 3 and 4 were permuted in the per-variant outputs: SHAP per class, average precision per class, CpG O/E per variant and its pairwise tests, the confusion matrices,
    the proximity tables and all figures with class names. All were regenerated. Corrected CpG O/E means: Alpha 0.4060, Beta 0.4083, Delta 0.4073, Mu 0.4114, Omicron 0.4106; the significant pairs are now
    Alpha-Beta, Alpha-Delta, Alpha-Omicron, Beta-Omicron and Delta-Omicron (still 5 of 10). The mapping was verified by matching all 716 genomes to their rows and by variant-defining spike mutations in each folder.
21. **Three-class TR and combined results changed** (item 2); 5-class results and all trinucleotide-only results are unchanged. McNemar (Table 5): the 3-class combined comparisons are no longer significant; only the 3-class TR
    comparisons RF vs NB and NB vs ET are.
