"""Referee scratch: independent coefficients (log-derivative recurrence, plain Python ints, no FLINT) for a few
quotients, and the first/last deviation from a given pattern.
n a(n) = -sum_{k=1}^n c(k) a(n-k),  c(k) = sum_{d | k, d in row} e_d d sigma(k/d)   (since log (q^d;q^d) =
-sum_m sigma(m) q^{dm}/m ... ) -- standard: q d/dq log prod (q^d;q^d)^{e_d} = -sum_k (sum_{d|k} e_d d sigma(k/d)) q^k.
Usage: python -X utf8 -P indep_check.py "row" pattern NMAX
"""
import sys


def sigma_list(N):
    s = [0] * (N + 1)
    for d in range(1, N + 1):
        for m in range(d, N + 1, d):
            s[m] += d
    return s


def coeffs(row, N):
    sig = sigma_list(N)
    c = [0] * (N + 1)
    for d, e in row:
        for m in range(1, N // d + 1):
            c[d * m] += e * d * sig[m]
    a = [0] * (N + 1)
    a[0] = 1
    for n in range(1, N + 1):
        s = 0
        for k in range(1, n + 1):
            s += c[k] * a[n - k]
        assert s % n == 0
        a[n] = -s // n
    return a


def main():
    row = [tuple(int(x) for x in t.split("^")) for t in sys.argv[1].split()]
    pat = sys.argv[2]
    N = int(sys.argv[3])
    a = coeffs(row, N)
    p = len(pat)
    bad = [n for n in range(N + 1) if ("+" if a[n] > 0 else "-" if a[n] < 0 else "0") != pat[n % p]]
    print(sys.argv[1], pat, "N =", N, "deviations:", len(bad), "first:", bad[:5], "last:", bad[-5:])


if __name__ == "__main__":
    main()
