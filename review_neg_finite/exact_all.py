"""Review 6 scratch: independent exact sign check (multi-modular, exact_crt.py) of all 225 weight <= -1/2 rows for
0 <= n <= max(10001, n0 from data/certify_w_neg_finite.csv), capped at 32768.
Usage: python -P exact_all.py"""
import csv
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from exact_crt import exact  # noqa: E402

rows = list(csv.DictReader(open(HERE.parent / "data" / "certify_w_neg_finite.csv")))
want = {"+": 1, "-": -1, "0": 0}
nbad = 0
for i, x in enumerate(rows):
    nmax = min(32768, max(10001, int(x["n0"])))
    row = [(int(t.split("^")[0]), int(t.split("^")[1])) for t in x["row"].split()]
    c, M = exact(row, nmax)
    assert max(abs(v) for v in c) < M // 2 ** 40, "CRT range too small"
    pat = x["pattern"]
    P = len(pat)
    bad = [n for n in range(nmax + 1) if ((c[n] > 0) - (c[n] < 0)) != want[pat[n % P]]]
    nbad += len(bad)
    print(f"[{i + 1}/{len(rows)}] {x['row']:28s} {pat:16s} n<={nmax} (n0={x['n0']}): violations {len(bad)} {bad[:5]}",
          flush=True)
print("TOTAL violations:", nbad)
