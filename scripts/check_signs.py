"""Exact sign check for all 447 rows of Table A.1 (Computation comp:exact (a); this is the check the proofs use).

For every row of ../data/predict_v2025.csv, a(n) for 0 <= n <= N is computed exactly by signs.EtaCoeffs (products of
truncated pentagonal and partition series in fmpz_poly; the partition series is the exact inverse of the pentagonal
series in fmpz_series), and sgn a(n) = s_{n mod P} is checked for every n <= N against the row's pattern.  The script
also checks that the pattern is among the header patterns that ../data/rows_v2025_<N>.csv (written by signs.py)
records as obeyed on [0, N].
Writes ../data/check_signs_<N>.log.
Usage: python -P check_signs.py [N]   (default 10000)"""
import csv
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from signs import EtaCoeffs, parse_row, sgn  # noqa: E402

N = int(sys.argv[1]) if len(sys.argv) > 1 else 10000
DATA = HERE.parent / "data"


def main():
    rows = list(csv.DictReader(open(DATA / "predict_v2025.csv", encoding="utf-8")))
    assert len(rows) == 447
    matched = {r["row"]: r["matched"].split(";")
               for r in csv.DictReader(open(DATA / f"rows_v2025_{N}.csv", encoding="utf-8"))}
    want = {"+": 1, "-": -1, "0": 0}
    E = EtaCoeffs(N)
    t0 = time.time()
    bad = 0
    maxdig = 0
    with open(DATA / f"check_signs_{N}.log", "w", encoding="utf-8") as out:
        for i, r in enumerate(rows, 1):
            row, pat = r["row"], r["pattern"]
            P = len(pat)
            c = E.coeffs(parse_row(row))
            viol = [n for n in range(N + 1) if sgn(c[n]) != want[pat[n % P]]]
            dig = max(len(str(abs(x))) for x in c)
            maxdig = max(maxdig, dig)
            ok = not viol and pat in matched.get(row, [])
            bad += not ok
            out.write(f"[{i}/447 {time.time() - t0:.0f}s] {row:28s} {pat:16s} n<={N}: violations {len(viol)} "
                      f"{viol[:5]}; listed in rows_v2025_{N}.csv: {pat in matched.get(row, [])}; max digits {dig}\n")
        out.write(f"TOTAL rows with a violation or a mismatch: {bad} (447 rows, n <= {N}); largest |a(n)| has {maxdig} "
                  f"digits\n")
    print(f"check_signs: {bad} bad rows of 447, n <= {N}, largest |a(n)| {maxdig} digits")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
