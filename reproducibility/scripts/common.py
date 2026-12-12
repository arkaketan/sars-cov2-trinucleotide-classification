"""Shared paths, data loading and constants for the reproducibility package."""
from pathlib import Path
import itertools, sys
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]          # .../COVID19
DATA = ROOT / "data" if (ROOT / "data").exists() else ROOT / "datasets"   # "data" in the GitHub layout, "datasets" in the original working folder
FASTA = ROOT / "NCBI_FASTA"
FREQ = "--freq" in sys.argv          # row-normalise the 64 trinucleotide columns to frequencies
OUT = ROOT / "reproducibility" / "outputs" / ("freq" if FREQ else "")
META = ROOT / "reproducibility" / "metadata"
FIG = OUT / "figures"
for p in (OUT, FIG, META):
    p.mkdir(parents=True, exist_ok=True)

SEED = 42
TRINUC = ["".join(t) for t in itertools.product("ACGT", repeat=3)]   # AAA..TTT, = CSV cols 0..63
TR_COLS = ["mono", "di", "tri", "quad", "pent", "hex"]

# class codes exactly as stored in the CSV files
LABELS_5 = {1: "Delta", 2: "Mu", 3: "Omicron", 4: "Alpha", 5: "Beta"}   # Encode codes of the CSVs (verified by exact feature match against NCBI_FASTA/, script 07)
LABELS_3 = {1: "Delta", 2: "Mu", 3: "Omicron"}
FASTA_DIR_TO_CODE5 = {"delta": 1, "mu": 2, "omicron": 3, "alpha": 4, "beta": 5}


def _codon(name):
    d = pd.read_csv(DATA / name)
    X = d.drop(columns="Encode").values.astype(float)
    if FREQ and X.shape[1] == 64:
        X = X / X.sum(1, keepdims=True)
    return d["Encode"].values.astype(int), X


def _tr(name):
    d = pd.read_csv(DATA / name)
    return d.drop(columns="Encode").values.astype(float)


def load_all():
    """Return {dataset: {descriptor: (X, y)}}.

    NOTE: NCBI_TR_Dataset.csv and Combined_5class_TR.csv are all-zero placeholders;
    the 5-class TR descriptor is NCBI_TR_Fixed_Dataset.csv (see KNOWN_ISSUES.md).
    """
    y5, c5 = _codon("Combined_5class_Codon.csv")
    t5 = _tr("NCBI_TR_Fixed_Dataset.csv")
    y3, c3 = _codon("Combined_3class_Codon.csv")
    t3 = _tr("Combined_3class_TR.csv")
    out = {}
    for ds, y, c, t in (("3-class", y3, c3, t3), ("5-class", y5, c5, t5)):
        out[ds] = {"Trinucleotide": (c, y), "Tandem repeat": (t, y),
                   "Combined 70-D": (np.hstack([c, t]), y)}
    return out
