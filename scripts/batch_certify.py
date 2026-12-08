"""Run certify.py on every row of weight <= -1/2 without zero residues (open rows, plus proved rows as a check).
Writes ../data/certify_w_neg.csv: row, status, pattern, n0 (asymptotic part proved for n >= n0), exact check range,
verdict.  The exact range comes from ../data/rows_v2025_10000.csv (all n <= 10^4 checked)."""
import csv
import sys
import time
import traceback
from fractions import Fraction as Fr
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from certify import certify  # noqa: E402

DATA = Path(__file__).resolve().parent.parent / "data"
EXACT_MAX = 10000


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
            if Fr(r["weight"]) <= Fr(-1, 2) and "0" not in r["pattern"]]
    check_patterns(rows)
    out = []
    t0 = time.time()
    for i, r in enumerate(rows):
        try:
            n0, rep = certify(r["row"], r["pattern"], verbose=False)
            if n0 is None:
                verdict, note = "FAILED", " | ".join(x for x in rep if "None" in x or "CONFLICT" in x)[:300]
            elif n0 <= EXACT_MAX + 1:
                verdict, note = "PROVED", ""
            else:
                verdict, note = "needs exact check to n0", ""
        except Exception as ex:  # noqa: BLE001
            n0, verdict, note = None, "ERROR", repr(ex)[:300]
        out.append({"row": r["row"], "status": r["status"], "pattern": r["pattern"], "weight": r["weight"],
                    "top_k": r["top_k"], "n0": n0, "exact_checked_to": EXACT_MAX, "verdict": verdict, "note": note})
        print(f"[{i + 1}/{len(rows)} {time.time() - t0:.0f}s] {r['status']:13s} {r['row']:28s} {r['pattern']:14s} n0={n0} {verdict} {note}",
              flush=True)
    with open(DATA / "certify_w_neg.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    from collections import Counter
    print(Counter((o["status"], o["verdict"]) for o in out))


if __name__ == "__main__":
    main()
