"""Review 6 scratch: recompute the error bounds of method_neg_finite.md sections 2-4 in mpmath, in absolute terms
(exact Q = floor(sqrt(N/s)), no normalization tricks), from an independent enumeration of principal terms, and compare
piece by piece with the normalized coefficients of RowNeg.f_terms:
    code piece(x) = sum coef x^b e^{-beta x}  must be  >= indep piece / (N^{-nu/2} |Lambda| e^x / sqrt(2 pi x))
and close to it (the code replaces Q by sqrt(N/s)).
Usage: python -P indep_bound.py r s "row" pattern [...]"""
import sys
from fractions import Fraction as Fr
from math import gcd, lcm, isqrt
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "scripts"))
sys.path.insert(0, str(HERE))
import certify  # noqa: E402
from certify_neg_finite import RowNeg  # noqa: E402

mp.mp.dps = 50


def M(x):
    """arb or Fraction -> mpf (midpoint)."""
    if isinstance(x, Fr):
        return mp.mpf(x.numerator) / x.denominator
    return mp.mpf(x.mid().str(45, radius=False))


def series(e, J):
    c = [1] + [0] * J
    for n in range(1, J + 1):
        for _ in range(abs(e)):
            if e > 0:
                for i in range(J, n - 1, -1):
                    c[i] -= c[i - n]
            else:
                for i in range(n, J + 1):
                    c[i] += c[i - n]
    return c


def principal(row, g):
    D = -sum(Fr(e * gcd(d, g) ** 2, d) for d, e in row)
    out = []
    if D <= 0:
        return out
    top = D / 24
    wts = [Fr(gcd(d, g) ** 2, d) for d, _ in row]
    ser = [series(e, int(top / wt) + 1) for (d, e), wt in zip(row, wts)]

    def rec(i, J, c):
        if i == len(row):
            if top - J > 0 and c != 0:
                out.append((top - J, abs(c)))
            return
        j = 0
        while J + j * wts[i] < top:
            rec(i + 1, J + j * wts[i], c * ser[i][j])
            j += 1
    rec(0, Fr(0), 1)
    return out


def f(y):
    return mp.e ** y / mp.sqrt(2 * mp.pi * y)


def run(rowstr, pattern, r, s):
    row = [(int(t.split("^")[0]), int(t.split("^")[1])) for t in rowstr.split()]
    rw = RowNeg(rowstr, 60, r, s)
    w = Fr(sum(e for _, e in row), 2)
    a = -w
    am, rr, ss = M(a), M(r), M(s)
    nu = 1 + am
    L = lcm(*[d for d, _ in row])
    ca = 1 if a <= 1 else mp.mpf(2) ** (am - 1)
    Z = (rr * rr / ss + ss) ** (am / 2)
    D0 = ca * (mp.gamma(am + 1) * (2 * mp.pi * mp.sqrt(ss)) ** (-am) + ss ** (am / 2))
    Smax = 0
    classes = []
    for g in [c for c in range(1, L + 1) if L % c == 0]:
        rho = mp.mpf(1)
        for d, e in row:
            rho *= (mp.mpf(d) / gcd(d, g)) ** (-mp.mpf(e) / 2)
        pts = principal(row, g)
        S = sum(rho * c * (D0 + Z * mp.exp(8 * mp.pi * M(mu) * rr / ss) * (mp.exp(2 * mp.pi * rr) - 1)) for mu, c in pts)
        Smax = max(Smax, S)
        classes += [(mu, c, rho) for mu, c in pts]
    rel = abs(Smax - M(rw.Smax)) / Smax
    mu_min = min(mu for mu, _, _ in classes)
    ymin = 4 * mp.pi * mp.sqrt(M(mu_min) * ss)
    if w.denominator == 2:
        m = int(nu - mp.mpf(1) / 2)
        Pm = sum(mp.factorial(m + j) / (mp.factorial(j) * mp.factorial(m - j)) * (2 * ymin) ** (-j) for j in range(m + 1))
        Cw = 1 + 2 * mp.exp(-2 * ymin) * Pm
    else:
        Cw = mp.mpf(1)
    Bmax = M(rw.Bmax)
    print(f"{rowstr} r={r} s={s}: Smax indep={mp.nstr(Smax, 12)} code={rw.Smax.mid().str(12)} rel.diff={mp.nstr(rel, 3)}; "
          f"Cw indep={mp.nstr(Cw, 12)} code={rw.Cw.mid().str(12)}")
    worst = {}
    P = len(pattern)
    for res in range(P):
        if pattern[res] == "0":
            continue
        for Mm, r2, gi, lam in rw.subclasses(P, res):
            terms = rw.f_terms(Mm, r2, gi, lam)
            ntail = 2 * len(rw.tail)
            na = len(terms) - ntail - 3
            R = mp.sqrt(M(rw.groups[gi][0]))
            L0 = abs(M(lam))
            for N in [mp.mpf(50) + M(rw.alpha), mp.mpf(301) + M(rw.alpha), mp.mpf(4000) + M(rw.alpha), mp.mpf(10 ** 6)]:
                if N < ss * 16:
                    continue
                Q = int(mp.floor(mp.sqrt(N / ss)))
                x = 4 * mp.pi * R * mp.sqrt(N)
                norm = N ** (-nu / 2) * L0 * f(x)
                EP = Smax / (mp.pi * N) * N ** (-am / 2) * Q * (Q + 1) / 2
                ER = mp.exp(2 * mp.pi * rr) * Bmax * Q * 2 / mp.mpf(Q + 1) * Z * N ** (-am / 2)
                Eb = 0
                for mu, c, rho in classes:
                    lam_t = mp.sqrt(M(mu)) / (61 * R)
                    ylow = 4 * mp.pi * mp.sqrt(M(mu) * ss)
                    Eb += Q * 2 * mp.pi * rho * c * M(mu) ** (nu / 2) * N ** (-nu / 2) * Cw * (f(lam_t * x) + f(ylow))
                Ea = 0
                for gj in range(gi + 1, len(rw.groups)):
                    for t in rw.groups[gj][1]:
                        if rw.vanishes_on(t, Mm, r2):
                            continue
                        g = gcd(Mm, t["k"])
                        Kmax = max(M(abs(rw.K(t, s_))) for s_ in range(r2 % g, t["k"], g))
                        lamt = mp.sqrt(M(t["key"]) / M(rw.groups[gi][0]))
                        Ea += N ** (-nu / 2) * 2 * mp.pi / t["k"] * M(t["mu"]) ** (nu / 2) * Kmax * Cw * f(lamt * x)
                xa = mp.mpf(x)
                code = [mp.mpf(0)] * 4
                for i, (cf, b, be) in enumerate(terms):
                    v = M(cf) * xa ** M(b) * mp.exp(-M(be) * xa)
                    idx = 0 if i < na else (1 if i < na + ntail else (2 if i < na + ntail + 2 else 3))
                    code[idx] += v
                for nm, ind, cd in [("a", Ea / norm, code[0]), ("b", Eb / norm, code[1]), ("EP", EP / norm, code[2]),
                                    ("ER", ER / norm, code[3])]:
                    if ind == 0 and cd == 0:
                        continue
                    q = ind / cd
                    worst[nm] = max(worst.get(nm, 0), q)
                    if q > 1 + mp.mpf(10) ** -20:
                        print("  CODE BELOW INDEPENDENT BOUND", nm, rowstr, Mm, r2, N, ind, cd)
    print("   max (independent piece)/(code piece):", {k: mp.nstr(v, 8) for k, v in worst.items()})


if __name__ == "__main__":
    r, s = Fr(sys.argv[1]), Fr(sys.argv[2])
    args = sys.argv[3:]
    for i in range(0, len(args), 2):
        run(args[i], args[i + 1], r, s)
