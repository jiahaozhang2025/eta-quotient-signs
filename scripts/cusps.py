"""Cusp growth data for F(q) = prod_d (q^d;q^d)^(e_d).

Near q = exp(2 pi i h/k - t), t -> 0+, with gcd(h,k)=1:
  log (q^d;q^d)_inf ~ -pi^2 gcd(d,k)^2 / (6 d k^2 t),
so log F ~ pi^2 Delta(k) / (6 k^2 t) with Delta(k) = -sum_d e_d gcd(d,k)^2 / d.
If Delta(k) > 0 the cusps h/k contribute exp(pi sqrt(2 Delta(k) n / 3) / k) to C(n)
(times n-power and a Kloosterman-type sum depending on n mod k, which may vanish).
The growth constant of the cusp class k is g(k) = sqrt(Delta(k)) / k.
Delta(k) depends only on gcd(k, d) for the d's present, so k ranges over 1..maxk.

Usage: python -P cusps.py "1^3 2^-7 3^-10 4^1 5^1" ...
"""
import sys
from fractions import Fraction as Fr
from math import gcd, sqrt, pi


def delta(row, k):
    return -sum(Fr(e * gcd(d, k) ** 2, d) for d, e in row)


def ranked(row, maxk=60):
    out = []
    for k in range(1, maxk + 1):
        D = delta(row, k)
        if D > 0:
            out.append((float(sqrt(D) / k), k, D))
    out.sort(reverse=True)
    return out


def parse_row(s):
    return tuple((int(t.split("^")[0]), int(t.split("^")[1])) for t in s.split())


if __name__ == "__main__":
    for s in sys.argv[1:]:
        row = parse_row(s)
        r = ranked(row)
        print(s, " weight", sum(e for _, e in row) / 2)
        for g, k, D in r[:6]:
            print(f"   k={k:3d}  Delta={str(D):>8}  g=sqrt(Delta)/k={g:.6f}  exp-rate pi*sqrt(2/3)*g={pi * sqrt(2 / 3) * g:.6f}")
