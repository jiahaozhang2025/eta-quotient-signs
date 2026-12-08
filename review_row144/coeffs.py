"""Reviewer (row 144): independent coefficients of F = f1^4 f2^4 / f3^2.

Two routes, neither using signs.EtaCoeffs:
  (1) exact integers for n <= NEX by the log-derivative recurrence n a(n) = sum_k c(k) a(n-k),
      c(k) = -sum_{delta | k} e_delta * delta * sigma(k/delta)   (pure Python);
  (2) modulo two 62-bit primes for n <= NMOD via Jacobi/Gauss identities (python-flint nmod_poly):
      f1^3 = sum (-1)^n (2n+1) q^{n(n+1)/2},  f1 f2 = phi(-q) psi(q) = (sum_n (-1)^n q^{n^2}) (sum_{n>=0} q^{n(n+1)/2}),
      F = f1^3(q) * f1^3(q^2) * phi(-q) psi(q) / P(q^3)^2,  P = Euler pentagonal series (inverted as a power series).
      CRT gives the symmetric residue mod p1 p2 (~2^124).
Then compare with the project's EtaCoeffs (the coefficients the proof uses).

Usage (from the project folder): python -P review_row144/coeffs.py [NEX] [NMOD]
Writes review_row144/a_indep.npy (int64 exact a(n), n <= NMOD) for the other reviewer scripts.
"""
import sys
import time
from pathlib import Path

import numpy as np
from flint import nmod_poly

HERE = Path(__file__).resolve().parent
NEX = int(sys.argv[1]) if len(sys.argv) > 1 else 3000
NMOD = int(sys.argv[2]) if len(sys.argv) > 2 else 425000
ROW = [(1, 4), (2, 4), (3, -2)]


def exact_recurrence(N):
    sig = [0] * (N + 1)
    for d in range(1, N + 1):
        for m in range(d, N + 1, d):
            sig[m] += d
    c = [0] * (N + 1)
    for dl, e in ROW:
        for m in range(1, N // dl + 1):
            c[dl * m] -= e * dl * sig[m]
    a = [0] * (N + 1)
    a[0] = 1
    for n in range(1, N + 1):
        s = 0
        for k in range(1, n + 1):
            s += c[k] * a[n - k]
        assert s % n == 0
        a[n] = s // n
    return a


def mod_route(N, p):
    L = N + 1

    def spread(coef_pairs):
        v = [0] * L
        for e, c in coef_pairs:
            if e < L:
                v[e] = (v[e] + c) % p
        return nmod_poly(v, p)

    def jac(step):  # f1^3(q^step)
        out, n = [], 0
        while step * n * (n + 1) // 2 < L:
            out.append((step * n * (n + 1) // 2, (-1) ** n * (2 * n + 1)))
            n += 1
        return spread(out)
    phi = []
    n = 0
    while n * n < L:
        phi.append((n * n, (-1) ** n * (1 if n == 0 else 2)))
        n += 1
    psi = []
    n = 0
    while n * (n + 1) // 2 < L:
        psi.append((n * (n + 1) // 2, 1))
        n += 1
    pent = []
    k = 0
    while True:  # P(q^3) = sum_k (-1)^k q^{3 k(3k-1)/2}, k in Z
        e1 = 3 * k * (3 * k - 1) // 2
        e2 = 3 * k * (3 * k + 1) // 2
        if e1 >= L and e2 >= L:
            break
        pent.append((e1, (-1) ** k))
        if k:
            pent.append((e2, (-1) ** k))
        k += 1
    P3 = spread(pent)
    invP3 = P3.inverse_series_trunc(L)
    r = jac(1).mul_low(jac(2), L)
    r = r.mul_low(spread(phi), L).mul_low(spread(psi), L)
    r = r.mul_low(invP3, L).mul_low(invP3, L)
    co = r.coeffs()
    return [int(co[i]) if i < len(co) else 0 for i in range(L)]


def main():
    t0 = time.time()
    a_ex = exact_recurrence(NEX)
    print(f"exact recurrence n <= {NEX}: done ({time.time() - t0:.0f}s); a(0..12) = {a_ex[:13]}")
    p1, p2 = (1 << 62) - 57, (1 << 62) - 87  # primes
    r1 = mod_route(NMOD, p1)
    r2 = mod_route(NMOD, p2)
    M = p1 * p2
    inv = pow(p1, -1, p2)
    a = []
    for x1, x2 in zip(r1, r2):
        x = (x1 + p1 * (((x2 - x1) * inv) % p2)) % M
        if x > M // 2:
            x -= M
        a.append(x)
    print(f"mod-p route n <= {NMOD}: done ({time.time() - t0:.0f}s); max |a| = {max(abs(x) for x in a):.3e}")
    bad = [n for n in range(NEX + 1) if a[n] != a_ex[n]]
    print(f"recurrence vs Jacobi/Gauss route, n <= {NEX}: {len(bad)} mismatches")
    sys.path.insert(0, str(HERE.parent / "scripts"))
    from signs import EtaCoeffs
    E = EtaCoeffs(250002)
    ap = E.coeffs(((1, 4), (2, 4), (3, -2)))
    bad = [n for n in range(250001) if ap[n] != a[n]]
    print(f"project EtaCoeffs vs Jacobi/Gauss route, n <= 250000: {len(bad)} mismatches {bad[:5]}")
    assert max(abs(x) for x in a) < 2 ** 62
    np.save(HERE / "a_indep.npy", np.array(a, dtype=np.int64))
    # signs, independent of the proof script
    want = {0: 1, 1: -1, 2: -1}
    viol = [n for n in range(NMOD + 1) if a[n] == 0 or (a[n] > 0) != (want[n % 3] > 0)]
    print(f"sign pattern +-- on n <= {NMOD}: {len(viol)} violations {viol[:5]}")
    print(f"total {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
