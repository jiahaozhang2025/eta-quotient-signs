"""Exact sign check beyond n = 10^4 for rows whose certified threshold n0 exceeds it.
Same exact integer arithmetic as the 10^4 table (signs.EtaCoeffs, FLINT fmpz_poly), plus an independent
cross-check: every coefficient is recomputed by the logarithmic-derivative recurrence
n a(n) = sum_{j=1}^n b(j) a(n-j), b(j) = -sum_{d | j, d in row} e_d d sigma(j/d), modulo three primes near 2^20
(numpy int64 dot products: products < 2^40, sums of <= 2^15 terms < 2^55, no overflow).

Usage: python -P exact_check_ext.py "row" pattern nmax"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from signs import EtaCoeffs, parse_row, sgn  # noqa: E402

PRIMES = [1048573, 1048571, 1048559]  # primes below 2^20


def modular_recurrence(row, nmax, p):
    """a(n) mod p for all n <= nmax (< p, so n is invertible mod p)."""
    assert nmax < p and nmax <= 2 ** 15
    sigma = [0] * (nmax + 1)
    for d in range(1, nmax + 1):
        for m in range(d, nmax + 1, d):
            sigma[m] += d
    b = [0] * (nmax + 1)
    for d, e in row:
        for j in range(d, nmax + 1, d):
            b[j] -= e * d * sigma[j // d]
    b = np.array([x % p for x in b], dtype=np.int64)
    a = np.zeros(nmax + 1, dtype=np.int64)
    a[0] = 1
    for n in range(1, nmax + 1):
        s = int(np.dot(b[1:n + 1], a[n - 1::-1] if n > 0 else a[:0])) % p
        a[n] = s * pow(n, -1, p) % p
    return a


def main(rowstr, pattern, nmax):
    row = parse_row(rowstr)
    c = EtaCoeffs(nmax).coeffs(row)
    P = len(pattern)
    want = {"+": 1, "-": -1, "0": 0}
    bad = [n for n in range(nmax + 1) if sgn(c[n]) != want[pattern[n % P]]]
    print(f"{rowstr} {pattern}: exact signs for 0 <= n <= {nmax}: {len(bad)} violations {bad[:10]}")
    print(f"  |a({nmax})| has {len(str(abs(c[nmax])))} digits")
    # independent cross-check of every coefficient modulo primes
    for p in PRIMES:
        got = modular_recurrence(row, nmax, p)
        mism = [n for n in range(nmax + 1) if int(got[n]) != c[n] % p]
        print(f"  mod {p}: all {nmax + 1} coefficients cross-checked by the log-derivative recurrence, {len(mism)} mismatches")
        assert not mism
    assert not bad
    print("  => exact check OK")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], int(sys.argv[3]))
