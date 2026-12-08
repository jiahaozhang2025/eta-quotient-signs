"""Reviewer (row 144): independent re-implementation of the Hecke decomposition and numerical checks of its consequences.

Uses only review_row144/a_indep.npy (coefficients from review_row144/coeffs.py, not EtaCoeffs) and none of the proof
script's code. g(N) = a((N-1)/4) for N = 1 mod 4, N <= 1,700,001.

 1. A different basis of V: T_w g for words w in WORDS (compositions of prime Hecke operators, product <= 49).
    Rank 10 on coefficients 0..80; same span as the proof's {T_m g : m in MS}; T_p-stable for all primes 5 <= p <= 431
    (exact rationals, coefficients 0..80); the T_p matrices commute.
 2. Numerical eigen-decomposition (mpmath, 50 digits) of T5 + T7/10, components g_mu of g, their T_p eigenvalues.
 3. Consequences of the multiplicity-one step, tested far beyond p = 431:
    - g_mu(N) = lambda_mu(N') u_mu(b) for every odd N <= 34693 (lambda from prime values + Hecke recursion);
    - Deligne |lambda(p)| <= 2p for the cusp components, lambda(p) = A(p) + B(p) p^2 for the Eisenstein ones,
      all primes 5 <= p <= 34693.
 4. 3-power data u_mu(b), b <= 9: case-B ratio a = u(b+1)/u(b) and |a|^2 (Li predicts 3 for 3 || level).
 5. For every N = 4n+1 <= 1,700,001: s(N) = b(N) - N'^2 T2(N') W(b, N' mod 12), with W from the reviewer's own closed form,
    and the ratio |s(N)| / (d(N') N' sum_cusp |u_mu(b)|), which Deligne forces to be <= 1.
Usage: python -P review_row144/hecke.py
"""
import time
from fractions import Fraction as Fr
from math import gcd
from pathlib import Path

import mpmath as mp
import numpy as np
from flint import fmpq_mat

HERE = Path(__file__).resolve().parent
mp.mp.dps = 50
NB = 80
CANDS = [(), (5,), (7,), (11,), (13,), (17,), (19,), (31,), (37,), (41,), (43,), (47,), (5, 7), (7, 7), (5, 5)]
WORDS = None
MS = [1, 5, 7, 11, 13, 17, 19, 23, 25, 29]  # the proof's generators, to compare spans

a = np.load(HERE / "a_indep.npy")
NMAX = 4 * (len(a) - 1) + 1
G = [0] * (NMAX + 1)
for n in range(len(a)):
    G[4 * n + 1] = int(a[n])


def chi(d):
    return (0, 1, 0, -1)[d % 4]


def primes_upto(n):
    s = bytearray([1]) * (n + 1)
    s[0:2] = b"\x00\x00"
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(n + 1) if s[i]]


def ev(word, N):
    """(T_{w_k} ... T_{w_1} g)(N) by recursion on the last operator: (T_p h)(N) = h(pN) + chi(p) p^2 h(N/p)."""
    if not word:
        return G[N]
    p, rest = word[-1], word[:-1]
    s = ev(rest, p * N)
    if N % p == 0:
        s += chi(p) * p * p * ev(rest, N // p)
    return s


def ev_m(m, N):
    """T_m g for m in MS via compositions: T_25 = T_5 T_5 - chi(5) 25."""
    if m == 1:
        return G[N]
    if m == 25:
        return ev((5, 5), N) - chi(5) * 25 * G[N]
    return ev((m,), N)


def tp_word(p, word, N):
    s = ev(word, p * N)
    if N % p == 0:
        s += chi(p) * p * p * ev(word, N // p)
    return s


def rank(rows):
    M = fmpq_mat(len(rows), len(rows[0]), [x for r in rows for x in r])
    return M.rref()[1]


def main():
    t0 = time.time()
    global WORDS
    rows = []
    chosen = []
    for w in CANDS:  # greedy: keep a word if it raises the rank
        row = [ev(w, N) for N in range(NB + 1)]
        if rank(rows + [row]) > len(rows):
            rows.append(row)
            chosen.append(w)
        if len(rows) == 10:
            break
    WORDS = chosen
    r = rank(rows)
    print(f"1. reviewer basis {WORDS}: rank {r} on coefficients 0..{NB}")
    theirs = [[ev_m(m, N) for N in range(NB + 1)] for m in MS]
    print(f"   proof basis rank {rank(theirs)}; rank of union {rank(rows + theirs)} (10 = same span)")
    # pivot coefficients: greedy independent columns
    piv = []
    for N in range(NB + 1):
        if rank([[rows[j][M] for M in piv + [N]] for j in range(10)]) == len(piv) + 1:
            piv.append(N)
        if len(piv) == 10:
            break
    S = fmpq_mat(10, 10, [rows[j][N] for N in piv for j in range(10)])  # S[i][j] = v_j(piv_i)
    Sinv = S.inv()
    A = fmpq_mat(NB + 1, 10, [rows[j][N] for N in range(NB + 1) for j in range(10)])
    mats = {}
    ps = [p for p in primes_upto(431) if p > 3]
    for p in ps:
        cols = []
        for w in WORDS:
            vec = [tp_word(p, w, N) for N in range(NB + 1)]
            x = Sinv * fmpq_mat(10, 1, [vec[N] for N in piv])
            full = A * x
            if any(full[N, 0] != vec[N] for N in range(NB + 1)):
                print(f"   T_{p} V not in V!")
                return
            cols.append([x[i, 0] for i in range(10)])
        mats[p] = fmpq_mat(10, 10, [cols[j][i] for i in range(10) for j in range(10)])
    print(f"   T_p V in V for all {len(ps)} primes 5..431 (reviewer basis, exact)  ({time.time() - t0:.0f}s)")
    comm = all(mats[p] * mats[q] == mats[q] * mats[p] for p in ps[:12] for q in ps[:12])
    print(f"   T_p T_q = T_q T_p on V for the first 12 primes: {comm}")

    # 2. numeric eigen-decomposition
    def tomp(M):
        return mp.matrix([[mp.mpf(int(M[i, j].p)) / int(M[i, j].q) for j in range(10)] for i in range(10)])
    T = tomp(mats[5]) + tomp(mats[7]) / 10
    E, ER = mp.eig(T)
    e1 = mp.matrix([1] + [0] * 9)
    c = mp.lu_solve(ER, e1)
    comps = []
    Mp = {p: tomp(mats[p]) for p in ps}
    for mu in range(10):
        x = [c[mu] * ER[i, mu] for i in range(10)]
        j = max(range(10), key=lambda i: abs(x[i]))
        lam = {}
        res = 0
        for p in ps:
            y = Mp[p] * mp.matrix(x)
            lam[p] = y[j] / x[j]
            res = max(res, max(abs(y[i] - lam[p] * x[i]) for i in range(10)))
        comps.append((x, lam, res))
    print(f"2. eigenvalues of T5 + T7/10 distinct: min gap {mp.nstr(min(abs(E[i] - E[j]) for i in range(10) for j in range(i)), 5)};"
          f" max eigen-residual over all p <= 431: {mp.nstr(max(cc[2] for cc in comps), 3)}")
    # basis coefficient arrays up to NC
    NC = NMAX // 49
    Bc = [[ev(w, N) if N % 2 else 0 for N in range(NC + 1)] for w in WORDS]

    def comp_coef(x, N):
        return sum(x[j] * Bc[j][N] for j in range(10))
    info = []
    for x, lam, _ in comps:
        u = [comp_coef(x, 3 ** b) for b in range(10)]
        info.append((x, lam, u))
    info.sort(key=lambda t: (mp.re(t[1][5]), mp.im(t[1][7])))
    for x, lam, u in info:
        print(f"   T5 = {mp.nstr(lam[5], 6)}, T7 = {mp.nstr(lam[7], 6)}, |u(0..3)| = {[mp.nstr(abs(v), 6) for v in u[:4]]}")
        print(f"      lambda(p), p = 11, 13, 19, 23, 31, 43: "
              f"{[mp.nstr(mp.chop(lam[p], tol=mp.mpf(10) ** -30), 6) for p in (11, 13, 19, 23, 31, 43)]}")

    # 3. multiplicativity and Deligne beyond 431
    primes = [p for p in primes_upto(NC) if p > 3]
    spf = list(range(NC + 1))
    for p in primes_upto(int(NC ** 0.5) + 1):
        for m in range(p * p, NC + 1, p):
            if spf[m] == m:
                spf[m] = p
    worst_mult, worst_del, worst_eis = mp.mpf(0), mp.mpf(0), mp.mpf(0)
    EIS = {(26, -48): (lambda n: 1, chi), (26, 48): (chi, lambda n: 1),
           (-26, -48): (lambda n: (0, 1, -1)[n % 3], lambda n: {1: 1, 11: 1, 5: -1, 7: -1}.get(n % 12, 0)),
           (-26, 48): (lambda n: {1: 1, 11: 1, 5: -1, 7: -1}.get(n % 12, 0), lambda n: (0, 1, -1)[n % 3])}
    summary = []
    for x, lam, u in info:
        is_eis = abs(abs(lam[5]) - 26) < 1e-30
        key = (int(mp.nint(mp.re(lam[5]))), int(mp.nint(mp.re(lam[7])))) if is_eis else None
        lp = {p: comp_coef(x, p) / u[0] for p in primes}
        for p in primes:
            if is_eis:
                A_, B_ = EIS[key]
                worst_eis = max(worst_eis, abs(lp[p] - (A_(p) + B_(p) * p * p)))
            else:
                worst_del = max(worst_del, abs(lp[p]) / (2 * p))
        # lambda(N') multiplicative via Hecke recursion
        cache = {1: mp.mpf(1)}

        def lam_pe(p, e):
            key2 = (p, e)
            if key2 not in cache:
                if e == 0:
                    cache[key2] = mp.mpf(1)
                elif e == 1:
                    cache[key2] = lp[p]
                else:
                    cache[key2] = lp[p] * lam_pe(p, e - 1) - chi(p) * p * p * lam_pe(p, e - 2)
            return cache[key2]
        wm = mp.mpf(0)
        for N in range(1, NC + 1, 2):
            m, b = N, 0
            while m % 3 == 0:
                m //= 3
                b += 1
            L = mp.mpf(1)
            mm = m
            while mm > 1:
                p = spf[mm]
                e = 0
                while mm % p == 0:
                    mm //= p
                    e += 1
                L *= lam_pe(p, e)
            pred = L * u[b]
            got = comp_coef(x, N)
            scale = max(abs(got), abs(pred), mp.mpf(1))
            wm = max(wm, abs(got - pred) / scale)
        worst_mult = max(worst_mult, wm)
        summary.append((is_eis, key, lam, u, lp))
    print(f"3. g_mu(N) = lambda_mu(N') u_mu(b) for all odd N <= {NC}: max relative error {mp.nstr(worst_mult, 3)}")
    print(f"   cusp components: max |lambda(p)|/(2p) over primes 5 <= p <= {NC}: {mp.nstr(worst_del, 6)}  (Deligne: <= 1)")
    print(f"   Eisenstein components: max |lambda(p) - A(p) - B(p)p^2| over primes <= {NC}: {mp.nstr(worst_eis, 3)}")

    # 4. 3-power data
    print("4. 3-power data of the cusp components:")
    Sb = [mp.mpf(0)] * 10
    caseB = []
    for is_eis, key, lam, u, lp in summary:
        if is_eis:
            continue
        for b in range(10):
            Sb[b] += abs(u[b])
        if abs(u[2]) > 1e-30:
            ratios = [u[b + 1] / u[b] for b in range(1, 9)]
            aA = (u[3] - 9 * u[1]) / u[2]
            fitA = max(abs(u[b + 1] - aA * u[b] - 9 * u[b - 1]) for b in range(2, 9))
            caseB.append((u, ratios[1]))
            print(f"   T5 = {mp.nstr(lam[5], 4)}, T7 = {mp.nstr(lam[7], 4)}: u(b+1)/u(b), b = 1..8: "
                  f"{[mp.nstr(r_, 6) for r_ in ratios]}")
            print(f"      |a|^2 = {mp.nstr(abs(ratios[1]) ** 2, 10)}; a = {mp.nstr(ratios[1], 10)}; case-A residual {mp.nstr(fitA, 3)};"
                  f" a_f(3)-type check u(2)/u(1) = {mp.nstr(u[2] / u[1], 8)}")
            print(f"      |u(b)|/3^b, b = 0..9: {[mp.nstr(abs(u[b]) / 3 ** b, 5) for b in range(10)]}")
        else:
            print(f"   T5 = {mp.nstr(lam[5], 4)}, T7 = {mp.nstr(lam[7], 4)}: max |u(1..9)| = {mp.nstr(max(abs(v) for v in u[1:]), 3)}")
    print(f"   sum_cusp |u(0)| = {mp.nstr(Sb[0], 8)}; sum_cusp |u(b)|/3^b, b = 1..9: {[mp.nstr(Sb[b] / 3 ** b, 5) for b in range(1, 10)]}")

    # 5. Eisenstein main term + Deligne envelope on every N <= NMAX
    u2c = caseB[0][0][2] if caseB else 0
    acB = caseB[0][1] if caseB else 0

    def S_of(b):
        if b < 10:
            return float(Sb[b])
        return float(2 * abs(u2c) * abs(acB) ** (b - 2))

    def W(b, cls):
        if b == 0:
            return Fr(1, 7) if cls % 12 == 1 else Fr(-1, 14)
        if b == 1:
            return Fr(-4, 7)
        return -(Fr((-1) ** b) + Fr(27, 7) * 9 ** (b - 1)) / 5
    # spf sieve to NMAX
    spf2 = np.arange(NMAX + 1, dtype=np.int64)
    for p in primes_upto(int(NMAX ** 0.5) + 1):
        sl = spf2[p * p::p]
        mask = sl == np.arange(p * p, NMAX + 1, p)
        sl[mask] = p
        spf2[p * p::p] = sl
    worst = (0.0, None)
    worst_margin = (1e9, None)
    t1 = time.time()
    for N in range(1, NMAX + 1, 4):
        m, b = N, 0
        while m % 3 == 0:
            m //= 3
            b += 1
        d, T2, mm = 1, 1.0, m
        while mm > 1:
            p = int(spf2[mm])
            e = 0
            while mm % p == 0:
                mm //= p
                e += 1
            d *= e + 1
            x = chi(p) / (p * p)
            T2 *= sum(x ** i for i in range(e + 1))
        main = m * m * T2 * float(W(b, m % 12))
        s = G[N] - main
        env = d * m * S_of(b)
        if env > 0:
            rr = abs(s) / env
            if rr > worst[0]:
                worst = (rr, N)
        elif abs(s) > 1e-3 * max(1.0, abs(main)) * 1e-6:
            worst = (float("inf"), N)
        if N >= 114:
            marg = abs(main) / env if env > 0 else float("inf")
            if marg < worst_margin[0]:
                worst_margin = (marg, N)
    print(f"5. all N = 4n+1 <= {NMAX}: max |b(N) - N'^2 T2 W| / (d(N') N' sum_cusp|u(b)|) = {worst[0]:.6f} at N = {worst[1]}"
          f"  (Deligne: <= 1)  ({time.time() - t1:.0f}s)")
    print(f"   min over N >= 114 of |main| / Deligne envelope (actual d, T2): {worst_margin[0]:.4f} at N = {worst_margin[1]}")
    print(f"total {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
