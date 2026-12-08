"""Reviewer (row 144): which 3-power candidates does the proof script consider, and is the case-A |a| <= 6 filter load-bearing?
Runs an instrumented copy of holo_row144.py (review_row144/holo_row144_instrumented.py) on the reviewer's coefficients."""
import sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "scripts"))
sys.path.insert(0, str(HERE))
import holo_row144_instrumented as H  # noqa: E402
A = np.load(HERE / "a_indep.npy")


def load_g():
    a = [int(A[n]) for n in range(H.NEX + 1)]
    g = [0] * (4 * H.NEX + 2)
    for n in range(H.NEX + 1):
        g[4 * n + 1] = a[n]
    return a, g


H.load_g = load_g
print("== as written ==")
H.main()
print("== without the |a| <= 6 filter on case A ==")
H.NOFILTER = True
H.main()
