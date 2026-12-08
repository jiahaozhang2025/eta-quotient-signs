"""Independent exact sign check of every row of the 2025 table for 0 <= n <= NMAX, by multimodular arithmetic
(review_neg_finite/exact_crt.py: nmod_poly over 18 primes near 2^62, CRT to the symmetric range, range guard).
This shares no code with signs.EtaCoeffs (fmpz_poly) or with the recurrence. Review 6 ran it on the 225 rows of
weight <= -1/2 (review_neg_finite/exact_all.log); this driver runs it on all 447 rows.

Usage: python -P exact_crt_all.py [NMAX [FIRST LAST]]
  default NMAX 10000, rows 1..447, log ../data/exact_crt_all.log; with FIRST LAST (1-based, inclusive) the log is
  ../data/exact_crt_all_FIRST_LAST.log, so several chunks can run in parallel."""
import csv
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(HERE / "review_neg_finite"))
from exact_crt import exact  # noqa: E402

NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 10000
rows = list(csv.DictReader(open(HERE / "data" / "predict_v2025.csv", encoding="utf-8")))
assert len(rows) == 447
want = {"+": 1, "-": -1, "0": 0}
FIRST, LAST = (int(sys.argv[2]), int(sys.argv[3])) if len(sys.argv) > 3 else (1, 447)
name = "exact_crt_all.log" if (FIRST, LAST) == (1, 447) else f"exact_crt_all_{FIRST}_{LAST}.log"
out = open(HERE / "data" / name, "w", encoding="utf-8")
t0 = time.time()
total = 0
for i, r in enumerate(rows, 1):
    if not FIRST <= i <= LAST:
        continue
    row = [(int(t.split("^")[0]), int(t.split("^")[1])) for t in r["row"].split()]
    pat = r["pattern"]
    c, M = exact(row, NMAX)
    big = max(abs(x) for x in c)
    assert big < M // 2 ** 40, f"CRT range too small for {r['row']}"
    P = len(pat)
    bad = [n for n in range(NMAX + 1) if ((c[n] > 0) - (c[n] < 0)) != want[pat[n % P]]]
    total += len(bad)
    line = (f"[{i}/447 {time.time() - t0:.0f}s] {r['status']:13s} w={r['weight']:5s} {r['row']:28s} {pat:16s} "
            f"n<={NMAX}: violations {len(bad)} {bad[:5]}; max digits {len(str(big))}")
    print(line, file=out, flush=True)
print(f"TOTAL violations: {total} (rows {FIRST}..{LAST} of 447, n <= {NMAX})", file=out, flush=True)
print(f"TOTAL violations: {total}")
