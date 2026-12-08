"""Run verify_indep.py's recurrence check on all 447 rows of Table A.1 (Computation comp:exact (c)).

For every row of ../data/predict_v2025.csv: a(n) for n <= N by the logarithmic-derivative recurrence in plain Python
integers (verify_indep.coeffs_recurrence, no FLINT), compared with signs.EtaCoeffs (FLINT), and the sign pattern checked.
Writes ../data/verify_indep_<N>.log.
Usage: python -P verify_indep_all.py [N]   (default 1000)"""
import csv
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from signs import EtaCoeffs, parse_row  # noqa: E402
from verify_indep import coeffs_recurrence, sigma_list  # noqa: E402

N = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
DATA = HERE.parent / "data"


def main():
    rows = list(csv.DictReader(open(DATA / "predict_v2025.csv", encoding="utf-8")))
    assert len(rows) == 447
    sig = sigma_list(N)
    E = EtaCoeffs(N)
    want = {"+": 1, "-": -1, "0": 0}
    t0 = time.time()
    bad_rows = 0
    with open(DATA / f"verify_indep_{N}.log", "w", encoding="utf-8") as out:
        for i, r in enumerate(rows, 1):
            row = parse_row(r["row"])
            pat = r["pattern"]
            a = coeffs_recurrence(row, N, sig)
            same = [int(x) for x in E.coeffs(row)[:N + 1]] == a
            viol = [n for n in range(N + 1) if ((a[n] > 0) - (a[n] < 0)) != want[pat[n % len(pat)]]]
            bad_rows += (not same) or bool(viol)
            print(f"[{i}/447 {time.time() - t0:.0f}s] {r['row']:28s} {pat:16s} recurrence==flint: {same}  "
                  f"violations n<={N}: {len(viol)} {viol[:3]}", file=out, flush=True)
        print(f"TOTAL rows with a mismatch or a violation: {bad_rows} (447 rows, n <= {N})", file=out, flush=True)
    print(f"TOTAL rows with a mismatch or a violation: {bad_rows}")


if __name__ == "__main__":
    main()
