"""Reviewer (row 144): run the proof script's main() on the reviewer's independent coefficients, then mutation tests.

Each run replaces holo_row144.load_g by a loader reading review_row144/a_indep.npy (Jacobi/Gauss route, not EtaCoeffs),
then (optionally) mutates one ingredient. Expected:
  baseline                                  -> PROVED
  MS without 29 (the write-up's control)    -> NOT PROVED
  trivial character in T_p                   -> NOT PROVED (or error)
  weight factor p^(k-1) with k = 2           -> NOT PROVED (or error)
  g(385) += 1 (one coefficient perturbed)    -> NOT PROVED (or error)
  PMAX = 101 (far below the Sturm-based 431) -> still PROVED: the script does not guard its own constants
  BCOEF = 40 (below the Sturm bound 72)      -> still PROVED (same remark)
Usage: python -P review_row144/mutations.py
"""
import contextlib
import io
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "scripts"))
import holo_row144 as H  # noqa: E402

A = np.load(HERE / "a_indep.npy")
ORIG = {k: getattr(H, k) for k in ("MS", "CHAR", "K_WT", "PMAX", "BCOEF")}


def loader(perturb=None):
    def load_g():
        a = [int(A[n]) for n in range(H.NEX + 1)]
        g = [0] * (4 * H.NEX + 2)
        for n in range(H.NEX + 1):
            g[4 * n + 1] = a[n]
        if perturb:
            g[perturb] += 1
        return a, g
    return load_g


def run(name, perturb=None, **over):
    for k, v in ORIG.items():
        setattr(H, k, v)
    for k, v in over.items():
        setattr(H, k, v)
    H.load_g = loader(perturb)
    buf = io.StringIO()
    try:
        with contextlib.redirect_stdout(buf):
            ok = H.main()
        res = "PROVED" if ok else "NOT PROVED"
    except Exception as e:  # noqa: BLE001
        res = f"error: {type(e).__name__}: {str(e)[:80]}"
    lines = [ln for ln in buf.getvalue().splitlines() if "NOT PROVED" in ln or "asymptotic" in ln or "=> " in ln]
    print(f"{name:45s} -> {res}   | {lines[-1] if lines else ''}", flush=True)


run("baseline (reviewer coefficients)")
run("MS without 29", MS=[1, 5, 7, 11, 13, 17, 19, 23, 25])
run("trivial character", CHAR=lambda n: n % 2)
run("weight factor k = 2", K_WT=2)
run("g(385) += 1", perturb=385)
run("PMAX = 101", PMAX=101)
run("BCOEF = 40", BCOEF=40)
