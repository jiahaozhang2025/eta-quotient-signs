"""Independent check (reviewer): coefficients of the two rows by the log-derivative recurrence
(no flint, no EtaCoeffs), compared with
  - the closed sign formulas of holomorphic_residues.md,
  - the Eisenstein combination EIS2 (all n, including n outside the residue class),
  - -chi_8(N)(r3(N)/24 + r3(N/9)/8) with r3 by brute-force counting.
Exact integers for n <= NEX; modulo two primes p ~ 2^20 for n <= NMOD.
"""
import sys
import time
import numpy as np

NEX = int(sys.argv[1]) if len(sys.argv) > 1 else 2500
NMOD = int(sys.argv[2]) if len(sys.argv) > 2 else 40000


def kron(a, n):
    """Kronecker symbol (a/n), n > 0, generic algorithm."""
    if n == 0:
        return 1 if abs(a) == 1 else 0
    res = 1
    while n % 2 == 0:
        n //= 2
        if a % 2 == 0:
            return 0
        res *= 1 if a % 8 in (1, 7) else -1
    # Jacobi (a/n), n odd
    a %= n
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                res = -res
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            res = -res
        a %= n
    return res if n == 1 else 0


def chi(D):
    return lambda n: kron(D, n) if n > 0 else 0


x12, xm4, xm3, x8 = chi(12), chi(-4), chi(-3), chi(8)
CH = {1: (lambda n: 1), 12: x12, -4: xm4, -3: xm3}


_DIV = {}


def build_divisors(N):
    tab = [[] for _ in range(N + 1)]
    for d in range(1, N + 1):
        for m in range(d, N + 1, d):
            tab[m].append(d)
    _DIV['t'] = tab


def divisors(n):
    t = _DIV.get('t')
    if t is not None and n < len(t):
        return t[n]
    return [d for d in range(1, n + 1) if n % d == 0]


def sigma_table(N):
    s = [0] * (N + 1)
    for d in range(1, N + 1):
        for m in range(d, N + 1, d):
            s[m] += d
    return s


def cvec(row, N, sig):
    """n a(n) = sum_{k=1}^n c(k) a(n-k) for F = prod (q^dl; q^dl)^e."""
    c = [0] * (N + 1)
    for dl, e in row:
        for m in range(1, N // dl + 1):
            c[dl * m] -= e * dl * sig[m]
    return c


def coeffs_exact(row, N, sig):
    c = cvec(row, N, sig)
    a = [1] + [0] * N
    for n in range(1, N + 1):
        s = 0
        for k in range(1, n + 1):
            s += c[k] * a[n - k]
        assert s % n == 0
        a[n] = s // n
    return a


def coeffs_mod(row, N, sig, p):
    c = np.array([x % p for x in cvec(row, N, sig)], dtype=np.int64)
    a = np.zeros(N + 1, dtype=np.int64)
    a[0] = 1
    for n in range(1, N + 1):
        s = int(np.dot(c[1:n + 1], a[n - 1::-1])) % p
        a[n] = s * pow(n, -1, p) % p
    return a


def is_prime(n):
    return n > 1 and all(n % q for q in range(2, int(n ** 0.5) + 1))


ROW2 = [(1, 5), (2, 2), (3, -3)]
ROW3 = [(1, 2), (2, 1), (3, -2), (4, 2)]
EIS2 = {
    2: [(-1, (1, 12, 2)), (1, (1, 12, 6)), (4, (12, 1, 2)), (-12, (12, 1, 6)),
        (-1, (-3, -4, 2)), (-3, (-3, -4, 6)), (4, (-4, -3, 2)), (4, (-4, -3, 6))],   # 2 * x_i
    5: [(1, (1, 12, 1)), (-1, (1, 12, 2)), (-1, (1, 12, 3)), (1, (1, 12, 6)),
        (-2, (12, 1, 1)), (4, (12, 1, 2)), (6, (12, 1, 3)), (-12, (12, 1, 6)),
        (-1, (-3, -4, 1)), (-1, (-3, -4, 2)), (-3, (-3, -4, 3)), (-3, (-3, -4, 6)),
        (2, (-4, -3, 1)), (4, (-4, -3, 2)), (2, (-4, -3, 3)), (4, (-4, -3, 6))],
}


def twoE(r, n):
    """2 * (coefficient of q^n in E'_r), n >= 1, from DS: sigma^{A,B}(m) = sum_{d|m} A(m/d) B(d) d."""
    tot = 0
    for x2, (A, B, t) in EIS2[r]:
        if n % t:
            continue
        m = n // t
        tot += x2 * sum(CH[A](m // d) * CH[B](d) * d for d in divisors(m))
    return tot


def closed_row2(n):
    """closed formula of the write-up, as an exact integer (n T(n) = sum chi(e) n/e)."""
    if n % 6 == 5:
        return -(2 + xm4(n)) * sum(x12(e) * (n // e) for e in divisors(n))
    if n % 6 == 2:
        m, j = n // 2, 0
        while m % 2 == 0:
            m //= 2
            j += 1
        return (2 ** (j + 2) - x12(m)) * sum(x12(e) * (m // e) for e in divisors(m))
    raise ValueError


def r3_table(N):
    r2 = np.zeros(N + 1, dtype=np.int64)
    s = int(N ** 0.5) + 1
    xs = np.arange(-s, s + 1)
    sq = xs * xs
    tot = (sq[:, None] + sq[None, :]).ravel()
    tot = tot[tot <= N]
    np.add.at(r2, tot, 1)
    r3 = np.zeros(N + 1, dtype=np.int64)
    for z in range(-s, s + 1):
        z2 = z * z
        if z2 <= N:
            r3[z2:] += r2[:N + 1 - z2]
    return r3


def main():
    t0 = time.time()
    sig = sigma_table(max(4 * NMOD + 8, NEX + 8))
    build_divisors(max(NMOD, NEX) + 8)
    # ---------------- exact
    a2 = coeffs_exact(ROW2, NEX, sig)
    a3 = coeffs_exact(ROW3, NEX, sig)
    print(f"exact coefficients to n = {NEX}: {time.time() - t0:.1f}s; a2[:12] = {a2[:12]}; a3[:12] = {a3[:12]}")
    bad_closed = [n for n in range(1, NEX + 1) if n % 6 in (2, 5) and closed_row2(n) != a2[n]]
    bad_eis = [(r, n) for r in (2, 5) for n in range(1, NEX + 1)
               if twoE(r, n) != (2 * a2[n] if n % 6 == r else 0)]
    print(f"row 1^5 2^2 3^-3, n <= {NEX}: closed formula mismatches {bad_closed[:5]}; "
          f"Eisenstein (all n, incl. off-class) mismatches {bad_eis[:5]}")
    neg = [n for n in range(1, NEX + 1) if n % 6 == 5 and not a2[n] < 0]
    pos = [n for n in range(1, NEX + 1) if n % 6 == 2 and not a2[n] > 0]
    print(f"   sign violations: n=5 mod 6 not <0: {neg[:5]}; n=2 mod 6 not >0: {pos[:5]}")
    R3 = r3_table(4 * max(NEX, NMOD) + 1)
    bad3 = []
    for n in range(2, NEX + 1, 3):
        N = 4 * n + 1
        want24 = -x8(N) * (int(R3[N]) + (3 * int(R3[N // 9]) if N % 9 == 0 else 0))  # 24 * a(n)
        if want24 != 24 * a3[n]:
            bad3.append(n)
    print(f"row 1^2 2^1 3^-2 4^2, n = 2 mod 3, n <= {NEX}: identity mismatches {bad3[:5]}")
    # r3 >= 1 for N = 1 mod 4 (Legendre), spot check
    print(f"   min r3(N), N = 1 mod 4, N <= {len(R3) - 1}: {int(R3[1::4].min())}")
    # ---------------- modular
    ps = [p for p in range(1048573, 1000000, -2) if is_prime(p)][:2]
    for p in ps:
        t1 = time.time()
        b2 = coeffs_mod(ROW2, NMOD, sig, p)
        b3 = coeffs_mod(ROW3, NMOD, sig, p)
        assert all(int(b2[n]) == a2[n] % p for n in range(NEX + 1))
        assert all(int(b3[n]) == a3[n] % p for n in range(NEX + 1))
        bc = [n for n in range(1, NMOD + 1) if n % 6 in (2, 5) and closed_row2(n) % p != int(b2[n])]
        be = [(r, n) for r in (2, 5) for n in range(1, NMOD + 1)
              if twoE(r, n) % p != (2 * int(b2[n]) % p if n % 6 == r else 0)]
        b3m = []
        for n in range(2, NMOD + 1, 3):
            N = 4 * n + 1
            want24 = -x8(N) * (int(R3[N]) + (3 * int(R3[N // 9]) if N % 9 == 0 else 0))
            if want24 % p != 24 * int(b3[n]) % p:
                b3m.append(n)
        print(f"mod p = {p}, n <= {NMOD}: row2 closed mismatches {bc[:5]}, Eisenstein mismatches {be[:5]}, "
              f"row3 mismatches {b3m[:5]}  ({time.time() - t1:.1f}s)")


if __name__ == "__main__":
    main()
