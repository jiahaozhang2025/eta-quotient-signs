"""Reviewer: exact re-check of every multiplier statement of holo_identity.py on all Schreier generators, with an
independent formula for the eta multiplier (Knopp, Modular Functions in Analytic Number Theory, Ch. 4 Thm 2;
Jacobi-symbol form, no Dedekind sums):

  eta(gamma tau) = v(gamma) (c tau + d)^{1/2} eta(tau),  c > 0, principal branch,
  v(gamma) = (d/c) e^{pi i/12 [(a+d)c - bd(c^2-1) - 3c]}                    (c odd)
  v(gamma) = (c/d)_* e^{pi i/12 [(a+d)c - bd(c^2-1) + 3d - 3 - 3cd]}       (c even),
  (c/d)_* = (c/|d|) * (-1 if c < 0 and d < 0 else 1).

Values are kept as exponents k mod 24 of e^{pi i k/12}.  For eta(delta tau): gamma_delta = (a, delta b; c/delta, d).
Checks:
  A. row 1^5 2^2 3^-3 on Gamma0(864) cap Gamma1(6): prod v(gamma_delta)^e = chi_12(d) (weight 2, (c tau+d)^2).
  B. chi_j = v(gamma_j)/v(gamma) = 1 for all j, all generators, for G (P = 6) and for g, Theta, Theta9 (P = 24).
  C. Theta/g and Theta9/g: prod v^e = 1 on all generators of Gamma0(576) cap Gamma1(24).
"""
import sys
from fractions import Fraction as Fr
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
from zero_proof import Group  # noqa: E402  (coset enumeration / Schreier generators: reviewed earlier)


def jacobi(a, n):
    assert n > 0 and n % 2 == 1
    a %= n
    res = 1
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


def v_eta(g):
    """exponent k (mod 24) with v(g) = e^{pi i k / 12}, for c > 0."""
    a, b, c, d = g
    assert c > 0 and a * d - b * c == 1
    if c % 2:
        s = jacobi(d, c)
        k = (a + d) * c - b * d * (c * c - 1) - 3 * c
    else:
        s = jacobi(c, abs(d))
        if c < 0 and d < 0:
            s = -s
        k = (a + d) * c - b * d * (c * c - 1) + 3 * d - 3 - 3 * c * d
    assert s in (1, -1)
    return (k + (12 if s == -1 else 0)) % 24


def v_quot(row, g):
    """exponent mod 24 of prod_delta v(gamma_delta)^e, gamma with c > 0."""
    a, b, c, d = g
    tot = 0
    for dl, e in row:
        assert c % dl == 0
        tot += e * v_eta((a, dl * b, c // dl, d))
    return tot % 24


def pos(g):
    a, b, c, d = g
    return (-a, -b, -c, -d) if c < 0 else g


def chi12(d):
    return {1: 1, 11: 1, 5: -1, 7: -1}.get(d % 12, 0)


def conj(g, j, P):
    a, b, c, d = g
    x = Fr(j, P)
    a2, b2, d2 = a + x * c, b + x * (d - a) - x * x * c, d - x * c
    assert a2.denominator == b2.denominator == d2.denominator == 1
    return (int(a2), int(b2), c, int(d2))


def main():
    ROW2 = ((1, 5), (2, 2), (3, -3))
    ROW3 = ((4, 2), (8, 1), (12, -2), (16, 2))
    TH = ((1, -6), (2, 15), (4, -6))
    TH9 = ((9, -6), (18, 15), (36, -6))

    G1 = Group(864, 6).enumerate()
    gens = [pos(g) for g in G1.gens if g[2] != 0]
    badA = [g for g in gens if v_quot(ROW2, g) != (0 if chi12(g[3]) == 1 else 12)]
    print(f"A. G on Gamma0(864) cap Gamma1(6): {len(gens)} generators with c != 0; multiplier != chi_12(d) on {len(badA)}")
    nneg = sum(chi12(g[3]) == -1 for g in gens)
    print(f"   (generators with chi_12(d) = -1: {nneg})")
    badB1 = [(g, j) for g in gens for j in range(1, 6) if v_quot(ROW2, pos(conj(g, j, 6))) != v_quot(ROW2, g)]
    print(f"B. translates of G (P = 6): chi_j != 1 on {len(badB1)} (generator, j) pairs")

    G2 = Group(576, 24).enumerate()
    gens = [pos(g) for g in G2.gens if g[2] != 0]
    print(f"   Gamma0(576) cap Gamma1(24): {len(G2.gens)} generators ({len(gens)} with c != 0)")
    for name, row in (("g", ROW3), ("Theta", TH), ("Theta9", TH9)):
        bad = [(g, j) for g in gens for j in range(1, 24) if v_quot(row, pos(conj(g, j, 24))) != v_quot(row, g)]
        print(f"B. translates of {name} (P = 24): chi_j != 1 on {len(bad)} (generator, j) pairs")
    for name, row in (("Theta", TH), ("Theta9", TH9)):
        bad = [g for g in gens if (v_quot(row, g) - v_quot(ROW3, g)) % 24 != 0]
        print(f"C. {name}/g multiplier != 1 on {len(bad)} generators")
    # control on the same generators: theta^3 composed with tau -> 3 tau is trivial on Gamma1(24) (expected pass)
    TH3 = ((3, -6), (6, 15), (12, -6))
    bad = [g for g in gens if (v_quot(TH3, g) - v_quot(ROW3, g)) % 24 != 0]
    print(f"   control theta^3(3 tau)/g: != 1 on {len(bad)} generators (expected 0: (3/d) = 1 on Gamma1(24))")
    # control: Theta/g on Gamma0(576) elements with d = 5 mod 24 (outside Gamma')
    import random
    random.seed(1)
    vals = {}
    for dm in (5, 7, 13, 17):
        for _ in range(200):
            c = 576 * random.randint(1, 5)
            d = random.randint(1, 10 ** 6)
            if d % 24 != dm or __import__("math").gcd(c, d) != 1:
                continue
            a = pow(d, -1, c)
            b = (a * d - 1) // c
            vals.setdefault(dm, set()).add((v_quot(TH, (a, b, c, d)) - v_quot(ROW3, (a, b, c, d))) % 24)
    print(f"   control: Theta/g multiplier exponent (units pi i/12) on Gamma0(576) by d mod 24: "
          f"{ {k: sorted(v) for k, v in vals.items()} }")


if __name__ == "__main__":
    main()
