"""Reviewer (row 144): is g = eta(4t)^4 eta(8t)^4 / eta(12t)^2 in M_3(Gamma0(144), chi_-4)?

(1) Gordon-Hughes-Newman conditions and the GHN character, by hand-coded arithmetic.
(2) Ligozat orders at every cusp c/d (d | N) for N = 144 and N = 72, exactly.
(3) Numerically (mpmath.eta, 40 digits): g(gamma tau) / ((c tau + d)^3 g(tau)) for random gamma in Gamma0(144), both signs
    of c, at tau = (-d + i s)/c (tau = -d/c + i s/|c|, so Im tau = Im gamma tau). It must equal chi_-4(d).
    Control: the same ratio is NOT 1 for d = 3 mod 4 (character nontrivial), and gamma in Gamma0(24) but not Gamma0(72) fails.
Usage: python -P review_row144/modular.py
"""
import random
from fractions import Fraction as Fr
from math import gcd

import mpmath as mp

ROW = [(4, 4), (8, 4), (12, -2)]
mp.mp.dps = 40


def chi_m4(d):
    return (0, 1, 0, -1)[d % 4]


def ghn(N):
    s1 = sum(dl * e for dl, e in ROW)
    s2 = sum((N // dl) * e for dl, e in ROW)
    return all(N % dl == 0 for dl, _ in ROW) and s1 % 24 == 0 and s2 % 24 == 0


def ligozat(N):
    out = {}
    for d in range(1, N + 1):
        if N % d:
            continue
        v = Fr(N, 24) * sum(Fr(gcd(d, dl) ** 2 * e, gcd(d, N // d) * d * dl) for dl, e in ROW)
        out[d] = v
    return out


def g(t):
    return mp.eta(4 * t) ** 4 * mp.eta(8 * t) ** 4 / mp.eta(12 * t) ** 2


def test(level, ntest, rng, cmult=(1, 2, 3)):
    worst = mp.mpf(0)
    mism = 0
    rows = []
    for _ in range(ntest):
        c = level * rng.choice(cmult) * rng.choice((1, -1))
        while True:
            d = rng.randrange(-5 * abs(c), 5 * abs(c))
            if gcd(c, d) == 1:
                break
        # a d - b c = 1
        a = pow(d, -1, abs(c)) if abs(c) > 1 else 1
        b = (a * d - 1) // c
        assert a * d - b * c == 1
        s = mp.mpf(rng.choice((1, 2, 3)))
        t = mp.mpf(-d) / c + 1j * s / abs(c)
        gt = (a * t + b) / (c * t + d)
        r = g(gt) / ((c * t + d) ** 3 * g(t))
        want = chi_m4(d)
        err = abs(r - want)
        worst = max(worst, err)
        if err > mp.mpf(10) ** -25:
            mism += 1
        rows.append((c, d, mp.nstr(r, 8)))
    return worst, mism, rows


def main():
    s = 1
    for dl, e in ROW:
        s *= Fr(dl) ** e
    print(f"GHN: s = prod delta^r = {s} = 2^16/3^2 -> character ((-1)^3 s / d) = (-1/d) = chi_-4 on gcd(d,6)=1")
    for N in (24, 48, 72, 144):
        print(f"GHN conditions at N = {N}: {ghn(N)}")
    for N in (72, 144):
        L = ligozat(N)
        print(f"Ligozat N = {N}: min order {min(L.values())}; orders {dict((d, str(v)) for d, v in L.items())}")
    rng = random.Random(144)
    w, m, rows = test(144, 30, rng)
    print(f"Gamma0(144), 30 random gamma: worst |ratio - chi_-4(d)| = {mp.nstr(w, 3)}, mismatches {m}")
    n3 = sum(1 for c, d, _ in rows if d % 4 == 3)
    print(f"  of which d = 3 mod 4 (ratio -1, nontrivial character): {n3}")
    w, m, rows = test(72, 20, rng, cmult=(1, 3))
    print(f"Gamma0(72) (odd multiples of 72): worst {mp.nstr(w, 3)}, mismatches {m}   [GHN predicts level 72 suffices]")
    w, m, rows = test(24, 12, rng, cmult=(1, 5))
    print(f"control Gamma0(24), c = 24*(odd, not div by 3): mismatches {m} of 12 (should be > 0)")


if __name__ == "__main__":
    main()
