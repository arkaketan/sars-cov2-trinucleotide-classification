r"""Tandem-repeat features (mono ... hex) of a SARS-CoV-2 genome.

Definition (recovered by reverse-engineering the shipped tables; it reproduces all 716 rows of
data/NCBI_TR_Fixed_Dataset.csv exactly, see tr_verification.csv):

    for unit length k = 1..6, scan the upper-case sequence left to right with the regular expression
        (.{k})\1{n-1,}          n = 6 copies for k = 1 (homopolymers), n = 3 copies for k = 2..6
    and report the number of DISTINCT unit strings (motifs) that occur at least once as such a run.

Details that matter for an exact match: every character counts, including N and IUPAC ambiguity codes
(a run of N is a mono-repeat of "N"); the scan is non-overlapping; the unit need not be primitive
(AAAAAA counts as a 6-mer unit when a run of >= 18 A is present); a motif is counted once however often it repeats.
Because the feature is the number of distinct repeating motifs, it is bounded (about 2-3 mono, 12-13 di, 12-18 tri, 0-2 quad/pent/hex).
"""
import re, sys

MIN_COPIES = {1: 6, 2: 3, 3: 3, 4: 3, 5: 3, 6: 3}
_PATTERNS = {k: re.compile(r"(.{%d})\1{%d,}" % (k, n - 1)) for k, n in MIN_COPIES.items()}
NAMES = ["mono", "di", "tri", "quad", "pent", "hex"]


def count_tandem_repeats(seq):
    """Return [mono, di, tri, quad, pent, hex]: distinct repeating motifs per unit length 1..6."""
    seq = seq.upper()
    return [len({m.group(1) for m in _PATTERNS[k].finditer(seq)}) for k in range(1, 7)]


def read_fasta(path):
    return "".join(l.strip() for l in open(path) if not l.startswith(">"))


if __name__ == "__main__":
    for p in sys.argv[1:]:
        print(p, dict(zip(NAMES, count_tandem_repeats(read_fasta(p)))))
