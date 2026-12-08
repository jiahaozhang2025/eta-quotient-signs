"""Review 6 scratch: independent mpmath check of the Bessel facts used by RowNeg, for every row of weight <= -1/2
and every (r, s) of the batch grid.
  (U') |I_{w-1}(y)| <= Cw e^y/sqrt(2 pi y)  for y >= ymin  (RowNeg.Cw, RowNeg.ymin)
  (L') I_{w-1}(x) >= e^x/sqrt(2 pi x) ell(x0) for x >= x0 >= 1 (RowNeg.ell)
  monotonicity of ell in x0.
Also recomputes mu_min independently: min over k | L of the principal mu (own Delta/24 - J enumeration, own series),
and asserts it equals the code's min over RowNeg.tail.
"""
import csv
import sys
from fractions import Fraction as Fr
from math import gcd, lcm
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "scripts"))
from certify_neg_finite import RowNeg  # noqa: E402

mp.mp.dps = 60
DATA = HERE.parent / "data"
GRID = [(Fr(1, 4), Fr(1)), (Fr(1, 8), Fr(1, 2)), (Fr(1, 2), Fr(2)), (Fr(1, 8), Fr(2)), (Fr(1, 2), Fr(1, 2))]


def mu_min_indep(row):
    """Least positive mu = Delta(k)/24 - sum j_d g_d^2/d over all k (k ranges over divisors of L suffices since mu
    depends on k through gcd(k,d)); j_d ranges over indices with nonzero coefficient of (x;x)^{e_d}.
    Enumerate with plain integers (series of (x;x)^e computed independently)."""
    L = lcm(*[d for d, _ in row])

    def series(e, J):
        # coefficients of prod (1-x^n)^e up to x^J, plain integer arithmetic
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
    best = None
    for k in range(1, L + 1):
        if L % k:
            continue
        D = -sum(Fr(e * gcd(d, k) ** 2, d) for d, e in row)
        if D <= 0:
            continue
        top = D / 24
        wts = [Fr(gcd(d, k) ** 2, d) for d, _ in row]
        ser = [series(e, int(top / wt) + 1) for (d, e), wt in zip(row, wts)]

        def rec(i, J, c):
            nonlocal best
            if i == len(row):
                mu = top - J
                if mu > 0 and c != 0 and (best is None or mu < best):
                    best = mu
                return
            j = 0
            while J + j * wts[i] < top:
                rec(i + 1, J + j * wts[i], c * ser[i][j])
                j += 1
        rec(0, Fr(0), 1)
    return best


def f(y):
    return mp.e ** y / mp.sqrt(2 * mp.pi * y)


def main():
    rows = [x for x in csv.DictReader(open(DATA / "predict_v2025.csv")) if Fr(x["weight"]) <= Fr(-1, 2)]
    worstU = mp.mpf(0)
    worstL = mp.mpf(0)
    nviol = 0
    seen = set()
    for x in rows:
        row = tuple((int(t.split("^")[0]), int(t.split("^")[1])) for t in x["row"].split())
        mmin = mu_min_indep(row)
        for r, s in GRID:
            rw = RowNeg(x["row"], 2, r, s)
            mmin_code = min(mu for mu, _, _ in rw.tail)
            assert mmin_code == mmin, (x["row"], mmin_code, mmin)
            key = (rw.w, mmin * s)
            if key in seen:
                continue
            seen.add(key)
            w = mp.mpf(rw.w.numerator) / rw.w.denominator
            ymin = 4 * mp.pi * mp.sqrt(mp.mpf(mmin.numerator) / mmin.denominator * mp.mpf(s.numerator) / s.denominator)
            assert abs(ymin - mp.mpf(rw.ymin.mid().str(40, radius=False))) < mp.mpf(10) ** -30
            Cw = mp.mpf(rw.Cw.upper().str(40, radius=False))
            # (U') on a geometric grid from ymin to 2000 (beyond, I ~ e^y/sqrt(2 pi y)(1 - ...) < bound trivially)
            ys = [ymin * (1 + mp.mpf(i) / 50) for i in range(0, 50)] + [ymin * mp.mpf(1.02) ** i for i in range(50, 600)]
            for y in ys:
                if y > 3000:
                    break
                v = abs(mp.besseli(w - 1, y)) / (Cw * f(y))
                worstU = max(worstU, v)
                if v > 1:
                    nviol += 1
                    print("U' violated", x["row"], r, s, y, v)
            # (L') at x0 in a grid, x in [x0, 100 x0]
            for x0 in [mp.mpf(1), mp.mpf(2), mp.mpf(5), mp.mpf(20), mp.mpf(80)]:
                from flint import arb
                el = rw.ell(arb(str(x0)))
                elv = mp.mpf(el.upper().str(40, radius=False))
                if elv <= 0:
                    continue
                for t in [1, 1.001, 1.1, 1.5, 3, 10, 100]:
                    xx = x0 * t
                    v = elv / (mp.besseli(w - 1, xx) / f(xx))
                    worstL = max(worstL, v)
                    if v > 1:
                        nviol += 1
                        print("L' violated", x["row"], x0, xx, v)
            # monotonicity of ell in x0
            from flint import arb
            prev = None
            for i in range(1, 400):
                x0 = arb(1) + arb(i) / 4
                el = rw.ell(x0)
                if prev is not None and not (el.mid() >= prev.mid()):
                    nviol += 1
                    print("ell not increasing", x["row"], x0, el, prev)
                prev = el
    print(f"distinct (w, mu_min*s) cases: {len(seen)}; worst |I|/(Cw f) = {mp.nstr(worstU, 6)}; "
          f"worst ell/(I/f) = {mp.nstr(worstL, 6)}; violations: {nviol}")


if __name__ == "__main__":
    main()
