"""Run the whole pipeline:  python run_all.py   (about 5-10 minutes on a laptop CPU)

Scripts 02-06 need only the CSV feature tables in ../data. Scripts 00, 01 and 07 additionally need the NCBI FASTA files:
they are run if NCBI_FASTA/ exists, or after downloading it with:  python scripts/fetch_ncbi_fasta.py   (or  python run_all.py --fetch)
"""
import subprocess, sys, pathlib
HERE = pathlib.Path(__file__).parent
S = HERE / "scripts"
FASTA = HERE.parent / "NCBI_FASTA"
py = lambda *a: subprocess.run([sys.executable, "-W", "ignore", *a], cwd=S).returncode

if "--fetch" in sys.argv and not FASTA.exists():
    if py("fetch_ncbi_fasta.py"): sys.exit("FASTA download failed")
steps = ["02_tables_cv_bootstrap_mcnemar.py", "03_cpg_anova.py", "04_figures.py", "05_proximity_table5.py", "06_compare_to_paper.py"]
if FASTA.exists():
    steps = ["00_accessions_and_qc.py", "01_verify_features_from_fasta.py", "07_recompute_tr.py"] + steps
else:
    print("NCBI_FASTA/ not found: skipping steps 00-01 (QC table and feature re-computation). "
          "Run  python scripts/fetch_ncbi_fasta.py  to enable them.")
for s in steps:
    print("\n" + "=" * 70 + "\n>>", s, "\n" + "=" * 70, flush=True)
    if py(s): sys.exit(f"{s} failed")
py("05_proximity_table5.py", "--exclude-query")
# second pass: frequency-normalised features (the representation described in the manuscript Methods) -> outputs/freq/
for s in ["02_tables_cv_bootstrap_mcnemar.py", "04_figures.py", "05_proximity_table5.py"]:
    if py(s, "--freq"): sys.exit(f"{s} --freq failed")
if py("05_proximity_table5.py", "--freq", "--exclude-query"): sys.exit("05 --freq --exclude-query failed")
print("\nAll done. Results: reproducibility/outputs/ (raw counts) and reproducibility/outputs/freq/ (frequencies, manuscript v18).")
