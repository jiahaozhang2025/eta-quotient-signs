"""Task A: exact coefficients a(n), 0 <= n <= NMAX, for all 447 rows of data/predict_v2025.csv,
and check sgn a(n) = s_{n mod P}.

Method (independent of the authors' code):
  * (q;q)_inf from Euler's pentagonal number theorem, p(n) from Euler's recurrence (Python ints);
  * (q^d;q^d)^{e_d} by truncated binary powering in flint fmpz_poly (exact integers), then q -> q^d;
  * F = product over d, truncated at q^NMAX.
Exactness check: the product F * prod_d (q^d;q^d)^{-e_d} is computed separately and must be 1 + O(q^{NMAX+1}),
and (q;q)*P(q) = 1 + O(q^{NMAX+1}) is checked once.

Output: taskA_exact_signs.log, taskA_coeffs/ (sign strings per row, for use by Task B sanity checks).
Usage: python taskA_exact_signs.py [NMAX]
"""
import csv
import os
import sys
import time

from common import ROOT, HERE, low_priority, parse_row, pentagonal, partitions, eta_power_series

low_priority()
from flint import fmpz_poly  # noqa: E402


def inflate(co, d, N):
    out = [0] * (N + 1)
    for i, c in enumerate(co):
        if i * d > N:
            break
        out[i * d] = c
    return out


def series_F(e, N, sign=1):
    res = fmpz_poly([1])
    for d, x in e.items():
        co = eta_power_series(sign * x, N // d)
        res = res.mul_low(fmpz_poly(inflate(co, d, N)), N + 1)
    co = [int(c) for c in res.coeffs()]
    return co + [0] * (N + 1 - len(co))


def main():
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 10000
    t0 = time.time()
    pe, pa = pentagonal(N), partitions(N)
    chk = (fmpz_poly(pe) * fmpz_poly(pa)).coeffs()[: N + 1]
    assert [int(c) for c in chk] == [1] + [0] * N, "pentagonal * partition != 1"
    rows = list(csv.DictReader(open(os.path.join(ROOT, "data", "predict_v2025.csv"))))
    outdir = os.path.join(HERE, "taskA_coeffs")
    os.makedirs(outdir, exist_ok=True)
    log = open(os.path.join(HERE, "taskA_exact_signs.log"), "w")

    def say(s):
        print(s)
        log.write(s + "\n")
        log.flush()

    say(f"Task A: exact signs for n <= {N}, {len(rows)} rows")
    nviol_rows = 0
    maxdig = 0
    signs_out = open(os.path.join(outdir, f"signs_{N}.csv"), "w", newline="")
    sw = csv.writer(signs_out)
    sw.writerow(["row", "signs"])
    for idx, r in enumerate(rows):
        e = parse_row(r["row"])
        P = int(r["period"])
        pat = r["pattern"]
        assert len(pat) == P
        a = series_F(e, N)
        inv = series_F(e, N, sign=-1)
        prod = fmpz_poly(a).mul_low(fmpz_poly(inv), N + 1).coeffs()
        prod = [int(c) for c in prod] + [0] * (N + 1 - len(prod))
        assert prod == [1] + [0] * N, f"inverse check failed for {r['row']}"
        sg = "".join("+" if c > 0 else ("-" if c < 0 else "0") for c in a)
        viol = [n for n in range(N + 1) if sg[n] != pat[n % P]]
        md = max(len(str(abs(c))) for c in a)
        maxdig = max(maxdig, md)
        sw.writerow([r["row"], sg])
        if viol:
            nviol_rows += 1
            say(f"VIOLATION row {r['row']} pattern {pat}: n = {viol[:20]} (total {len(viol)})")
        else:
            say(f"ok {idx+1:3d} {r['row']:28s} P={P:2d} pattern {pat:12s} max digits {md}")
    signs_out.close()
    say(f"rows with violations: {nviol_rows} of {len(rows)}; largest |a(n)| has {maxdig} digits; "
        f"time {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
