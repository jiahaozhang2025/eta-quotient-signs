"""Independent exact check of eta-quotient coefficients (shares no code with signs.py / flint).

For F = prod_d (q^d;q^d)_inf^(e_d) = sum a(n) q^n, the logarithmic derivative gives
  n a(n) = - sum_{k=1}^n c(k) a(n-k),   c(k) = sum_{d | k} e_d * d * sigma(k/d),
since q d/dq log (q^d;q^d)_inf = - sum_m d m q^(dm) / (1 - q^(dm)) = - sum_k [d|k] d sigma(k/d) q^k.
Plain Python integers, O(N^2).  Prints the first n where sign a(n) differs from the listed
pattern, the exact a(n) there, and compares the full array with signs.py's flint result.

Usage: python -P verify_indep.py N "1^3 2^-7 3^-10 4^1 5^1:+-+-++" ...
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))


def sigma_list(N):
    s = [0] * (N + 1)
    for d in range(1, N + 1):
        for m in range(d, N + 1, d):
            s[m] += d
    return s


def coeffs_recurrence(row, N, sig):
    c = [0] * (N + 1)
    for d, e in row:
        for m in range(1, N // d + 1):
            c[d * m] += e * d * sig[m]
    a = [0] * (N + 1)
    a[0] = 1
    for n in range(1, N + 1):
        s = 0
        for k in range(1, n + 1):
            ck = c[k]
            if ck:
                s += ck * a[n - k]
        q, r = divmod(-s, n)
        assert r == 0, (n, r)
        a[n] = q
    return a


def main():
    N = int(sys.argv[1])
    sig = sigma_list(N)
    from signs import EtaCoeffs, parse_row  # only for the cross-comparison
    E = EtaCoeffs(N)
    for arg in sys.argv[2:]:
        rs, pat = arg.split(":")
        row = parse_row(rs)
        a = coeffs_recurrence(row, N, sig)
        b = E.coeffs(row)
        same = a == b
        want = {"+": 1, "-": -1, "0": 0}
        viol = [n for n in range(N + 1) if ((a[n] > 0) - (a[n] < 0)) != want[pat[n % len(pat)]]]
        first = viol[0] if viol else None
        print(f"{rs:28s} listed {pat:14s} recurrence==flint: {same}  violations<= {N}: {len(viol)}"
              + (f"  first n={first} (n mod {len(pat)} = {first % len(pat)}, listed '{pat[first % len(pat)]}'),"
                 f" a(n) = {a[first]:.6e}" if first is not None else ""))


if __name__ == "__main__":
    main()
