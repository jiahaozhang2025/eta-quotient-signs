"""Rows of weight <= -1/2 WITH zero residues: certify the nonzero residues with certify.Row (same argument as
certify.certify); the zero residues are left for a separate (algebraic) proof.  Does not modify certify.py.
Writes ../data/certify_w_neg_zeros.csv."""
import csv
import sys
import time
from fractions import Fraction as Fr
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from certify import A, Row  # noqa: E402

DATA = Path(__file__).resolve().parent.parent / "data"


def certify_nonzero(s, pattern):
    rw = Row(s)
    P = len(pattern)
    worst, notes = 0, []
    for r in range(P):
        if pattern[r] == "0":
            continue
        for M, r2, gi, lam in rw.subclasses(P, r):
            if gi is None:
                return None, f"no exponential term on {r2} mod {M}"
            if (lam > 0) != (pattern[r] == "+"):
                return None, f"CONFLICT at {r2} mod {M}"
            N0 = rw.N0_for(rw.f_terms(M, r2, gi, lam), A(rw.groups[gi][0]).sqrt())
            if N0 is None:
                return None, f"no N0 at {r2} mod {M}"
            worst = max(worst, N0)
    return int(-(-(Fr(worst) - rw.alpha) // 1)), ""


def check_patterns(rows):
    """Each certified pattern must be the printed one (data/pattern_provenance.csv) and must agree with the
    exact coefficients for n <= 10^4 (data/rows_v2025_10000.csv, column 'matched')."""
    prov = {r["row"]: r["pattern"] for r in csv.DictReader(open(DATA / "pattern_provenance.csv"))}
    data = {r["row"]: r["matched"].split(";") for r in csv.DictReader(open(DATA / "rows_v2025_10000.csv"))}
    for r in rows:
        assert prov[r["row"]] == r["pattern"], ("pattern differs from the printed table", r["row"])
        assert r["pattern"] in data[r["row"]], ("pattern fails for some n <= 10^4", r["row"])


def main():
    rows = [r for r in csv.DictReader(open(DATA / "predict_v2025.csv"))
            if Fr(r["weight"]) <= Fr(-1, 2) and "0" in r["pattern"]]
    check_patterns(rows)
    out = []
    t0 = time.time()
    for i, r in enumerate(rows):
        try:
            n0, note = certify_nonzero(r["row"], r["pattern"])
        except Exception as ex:  # noqa: BLE001
            n0, note = None, "ERROR " + repr(ex)[:200]
        zeros = [str(j) for j, c in enumerate(r["pattern"]) if c == "0"]
        verdict = ("nonzero residues PROVED; zero residues need proof" if n0 is not None and n0 <= 10001
                   else "FAILED")
        out.append({"row": r["row"], "status": r["status"], "pattern": r["pattern"], "weight": r["weight"],
                    "zero_residues": " ".join(zeros), "n0_nonzero": n0, "verdict": verdict, "note": note})
        print(f"[{i + 1}/{len(rows)} {time.time() - t0:.0f}s] {r['status']:13s} {r['row']:28s} {r['pattern']:14s} "
              f"zeros at {','.join(zeros)} n0={n0} {note}", flush=True)
    with open(DATA / "certify_w_neg_zeros.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    from collections import Counter
    print(Counter((o["status"], o["verdict"]) for o in out))


if __name__ == "__main__":
    main()
