"""Exact proof of identities for the holomorphic residue classes of two rows of BHHK Table 1.

On some residue classes the generating function has no exponential growth: the residue component is a holomorphic
modular form. For two rows it equals an explicit form with an obviously signed formula:

  Row 1^5 2^2 3^-3 (weight 2), G = eta(t)^5 eta(2t)^2 / eta(3t)^3 = F (alpha = 0):
     G_r = Eisenstein combination E'_r  (r = 2, 5 mod 6), E'_r in M_2(Gamma0(864), chi_12).

  Row 1^2 2^1 3^-2 4^2 (weight 3/2), g(t) = G(4t) = eta(4t)^2 eta(8t) eta(12t)^-2 eta(16t)^2 = sum a(n) q^(4n+1):
     g_R = -chi_8(R) (Theta_R / 24 + Theta9_R / 8)  (R = 9, 21 mod 24),
     Theta = theta^3 = eta(2t)^15 / (eta(t)^6 eta(4t)^6),  Theta9(t) = Theta(9t).

Proof of each identity D = g_r - (comparison) = 0 (same pattern as zero_proof.py):
 1. Gamma' = Gamma0(M) cap Gamma1(Q), P | Q | M, lcm(levels, P^2) | M. Its Schreier generators come from zero_proof.Group.
 2. Each restricted eta quotient X_r transforms under Gamma' with X's own multiplier (chi_j = 1 on generators; zero_proof).
 3. All pieces share one multiplier on Gamma':
    - for the eta comparisons, X / g is a weight-0 eta quotient, and its multiplier is checked = 1 on the generators;
    - for the Eisenstein comparison, the multiplier of g is checked = chi(d) on the generators. Then E' lies in
      M_k(Gamma0(u v t), A B) (Diamond-Shurman Thms 4.5.2, 4.6.2).
 4. g_r is holomorphic at every cusp of Gamma': its principal parts vanish exactly (zero_proof.pp_zero_at). The
    comparisons are holomorphic modular forms.
 5. D^24 has trivial multiplier. If every coefficient of D with exponent <= w mu / 12 vanishes (mu = [SL2(Z):Gamma']),
    then D = 0 (valence formula, as in zero_proof.py).

Eta multiplier for c > 0 (Apostol Thm 3.4, eta(gamma t) = eps (-i(ct+d))^(1/2) eta(t), eps = exp(pi i [(a+d)/(12c) - s(d,c)])):
  eta(delta gamma t) = eta(gamma_delta (delta t)), gamma_delta = (a, delta b; c/delta, d), so
  prod eta(delta gamma t)^e_delta = exp(pi i S) (-i(ct+d))^(sum e / 2) G(t),  S = sum e_delta [(a+d) delta/(12 c) - s(d, c/delta)].
For weight 0 the square-root factors cancel exactly. For integral weight w, (-i(ct+d))^w = exp(-pi i w/2)(ct+d)^w.

Usage: python -P holo_identity.py
"""
import sys
import time
from fractions import Fraction as Fr
from math import gcd
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from zero_proof import Group, candidate_groups, chi_trivial, index_gamma, lcm, parse_row, pp_zero_at  # noqa: E402
from signs import EtaCoeffs  # noqa: E402
from zuckerman import dedekind_s  # noqa: E402

# ---------------------------------------------------------------- characters and Eisenstein series
CHI = {
    1: (1, lambda n: 1),
    -4: (4, lambda n: (0, 1, 0, -1)[n % 4]),
    -3: (3, lambda n: (0, 1, -1)[n % 3]),
    12: (12, lambda n: {1: 1, 11: 1, 5: -1, 7: -1}.get(n % 12, 0)),
    8: (8, lambda n: {1: 1, 7: 1, 3: -1, 5: -1}.get(n % 8, 0)),
}


def divisors(n):
    small, large = [], []
    d = 1
    while d * d <= n:
        if n % d == 0:
            small.append(d)
            if d * d != n:
                large.append(n // d)
        d += 1
    return small + large[::-1]


def eis_coeffs(k, A, B, t, nmax):
    """n >= 1 coefficients of (E_k^{A,B}(t tau) - const)/2 in Diamond-Shurman normalization:
    sum_{d | m} A(m/d) B(d) d^(k-1), m = n/t."""
    a, b = CHI[A][1], CHI[B][1]
    c = [0] * (nmax + 1)
    for n in range(t, nmax + 1, t):
        m = n // t
        c[n] = sum(a(m // d) * b(d) * d ** (k - 1) for d in divisors(m))
    return c


# ---------------------------------------------------------------- multipliers
def eta_S(row, g):
    """S = sum e [(a+d) delta/(12c) - s(d, c/delta)] for gamma = (a,b,c,d) with c > 0 (exponent of exp(pi i S))."""
    a, b, c, d = g
    S = Fr(0)
    for dl, e in row:
        C = c // dl
        S += e * (Fr((a + d) * dl, 12 * c) - dedekind_s(d % C, C))
    return S


def pos(g):
    a, b, c, d = g
    return (-a, -b, -c, -d) if c < 0 else g


def ratio_trivial(row_x, row_g, gens):
    """multiplier of the weight-0 eta quotient X/g is 1 on gens."""
    diff = {}
    for dl, e in row_x:
        diff[dl] = diff.get(dl, 0) + e
    for dl, e in row_g:
        diff[dl] = diff.get(dl, 0) - e
    q = [(dl, e) for dl, e in diff.items() if e]
    assert sum(e for _, e in q) == 0
    assert sum(dl * e for dl, e in q) % 24 == 0
    for g in gens:
        g = pos(g)
        if g[2] == 0:
            continue  # +-T^b: X/g has integral q-exponents, and -I is not in Gamma'
        if (eta_S(q, g) / 2).denominator != 1:
            return False, g
    return True, None


def char_matches(row_g, w, A, gens):
    """multiplier of g (integral weight w, automorphy (ct+d)^w) equals chi_A(d) on gens.
    For c > 0: v = exp(pi i (S - w/2)); c < 0 is reduced to -gamma (needs chi(-1) = (-1)^w)."""
    cond, ch = CHI[A]
    assert ch(cond - 1) == (-1) ** w
    for g in gens:
        g = pos(g)
        if g[2] == 0:
            continue
        x = eta_S(row_g, g) - Fr(w, 2)  # v = exp(pi i x) must be chi(d) = +-1
        want = 0 if ch(g[3]) == 1 else 1
        if ch(g[3]) == 0 or (x - want) % 2 != 0:
            return False, g
    return True, None


def eta_holomorphic(row, N):
    """Ligozat: order of prod eta(delta t)^e at every cusp of Gamma0(N) is >= 0."""
    for c in divisors(N):
        tot = sum(Fr(gcd(c, dl) ** 2 * e, dl) for dl, e in row)
        if tot < 0:
            return False
    return True


# ---------------------------------------------------------------- the identities
def series(row, N):
    """coefficients of prod eta(delta t)^e = sum x(m) q^m, m = 0..N (requires integral alpha)."""
    alpha = Fr(sum(dl * e for dl, e in row), 24)
    assert alpha.denominator == 1 and alpha >= 0  # integral, nonnegative exponents (review_holo note 4)
    E = EtaCoeffs(N + 1)
    f = E.coeffs(row)
    out = [0] * (N + 1)
    for n in range(N + 1):
        m = n + int(alpha)
        if 0 <= m <= N:
            out[m] = f[n]
    return out, int(alpha)


def prove_identity(name, row_g, w, P, R, eta_cmp=(), eis_cmp=(), eis_char=None, eis_level=1, verbose=True):
    """D = g_R - sum c X_R - sum x E  (R: residue of the q-exponent mod P)."""
    t0 = time.time()
    rows = [row_g] + [x for _, x in eta_cmp]
    L = 1
    for rw in rows:
        for dl, _ in rw:
            L = lcm(L, dl)
    L = lcm(L, eis_level)
    grp = None
    for idx, M, Q in candidate_groups(L, P):
        if idx > 400000:
            break
        if M % eis_level:
            continue
        G = Group(M, Q).enumerate()
        if len(G.order) != idx or not all(G.contains(g) for g in G.gens):
            raise RuntimeError("group enumeration failed")
        ok = all(chi_trivial(rw, P, G.gens)[0] for rw in rows)
        if ok:
            grp = G
            break
    if grp is None:
        return False, "no group"
    msgs = [f"Gamma0({grp.M}) cap Gamma1({grp.Q}): index {len(grp.order)}, {len(grp.gens)} generators, "
            f"{len(grp.cusps)} cusp classes; translates share each multiplier"]
    ok = True
    for c, x in eta_cmp:
        r1, g1 = ratio_trivial(x, row_g, grp.gens)
        h = eta_holomorphic(x, grp.M)
        msgs.append(f"comparison {x}: same multiplier as g: {r1}; holomorphic at all cusps: {h}")
        ok &= r1 and h
    if eis_cmp:
        # hypotheses of Diamond-Shurman Thms 4.5.2/4.6.2 (review_holo notes 1, 2)
        for _, (A, B, t) in eis_cmp:
            cA, fA = CHI[A]
            cB, fB = CHI[B]
            assert all(fA(d) * fB(d) == CHI[eis_char][1](d) for d in range(1, 4 * grp.M) if gcd(d, grp.M) == 1)
            assert fA(cA - 1) * fB(cB - 1) == (-1) ** int(w)  # parity (psi phi)(-1) = (-1)^k
            assert (A, B) != (1, 1)
            if A == 1:
                assert B == eis_char  # the constant-term check below weights all A = 1 terms by L(1-k, B) for one B
        r1, g1 = char_matches(row_g, w, eis_char, grp.gens)
        msgs.append(f"multiplier of g = chi_{eis_char}(d) on Gamma': {r1}; Eisenstein levels divide {grp.M}: "
                    f"{all(grp.M % (CHI[A][0] * CHI[B][0] * t) == 0 for _, (A, B, t) in eis_cmp)}")
        ok &= r1 and all(grp.M % (CHI[A][0] * CHI[B][0] * t) == 0 for _, (A, B, t) in eis_cmp)
        const = sum(x for x, (A, B, t) in eis_cmp if A == 1)
        msgs.append(f"constant term of E' = L(1-k, B) * {const} / 2 (needs 0): {const == 0}")
        ok &= const == 0
    # principal parts of g_R
    gal = Fr(sum(dl * e for dl, e in row_g), 24)
    rF = (R - gal) % P  # residue of the F-index n = exponent - alpha
    assert gal.denominator == 1
    gtest, _ = series(row_g, 50 * P)
    assert any(gtest[m] for m in range(R, 50 * P + 1, P)), "residue class of g is identically zero here"  # note 3
    cache = {}
    fail = None
    for a, c in grp.cusps:
        if c == 0:
            continue
        good, lam = pp_zero_at(row_g, int(2 * w), P, int(rF), a, c, cache)
        if not good:
            fail = (a, c, lam)
            break
    msgs.append(f"principal parts of g_R vanish at all cusps: {fail is None}" + (f" (fails at {fail})" if fail else ""))
    ok &= fail is None
    # coefficient check
    mu = len(grp.order)
    bound = Fr(w) * mu / 12
    N = int(bound) + 1
    gc, _ = series(row_g, N)
    D = [gc[m] if m % P == R else 0 for m in range(N + 1)]
    for c, x in eta_cmp:
        xc, _ = series(x, N)
        for m in range(N + 1):
            if m % P == R:
                D[m] -= c * xc[m]
    for xcoef, (A, B, t) in eis_cmp:
        e = eis_coeffs(w, A, B, t, N)
        for m in range(1, N + 1):
            D[m] -= xcoef * e[m]
    nz = [m for m in range(N + 1) if D[m] != 0]
    msgs.append(f"coefficients of D with exponent <= {float(bound):.1f} all zero: {not nz}" + (f" (first {nz[:3]})" if nz else ""))
    ok &= not nz
    if verbose:
        print(name)
        for s in msgs:
            print("   ", s)
        print(f"    => {'PROVED' if ok else 'NOT PROVED'}  ({time.time() - t0:.1f}s)", flush=True)
    return ok, msgs


ROW2 = parse_row("1^5 2^2 3^-3")
EIS2 = {
    2: [(Fr(-1, 2), (1, 12, 2)), (Fr(1, 2), (1, 12, 6)), (Fr(2), (12, 1, 2)), (Fr(-6), (12, 1, 6)),
        (Fr(-1, 2), (-3, -4, 2)), (Fr(-3, 2), (-3, -4, 6)), (Fr(2), (-4, -3, 2)), (Fr(2), (-4, -3, 6))],
    5: [(Fr(1, 2), (1, 12, 1)), (Fr(-1, 2), (1, 12, 2)), (Fr(-1, 2), (1, 12, 3)), (Fr(1, 2), (1, 12, 6)),
        (Fr(-1), (12, 1, 1)), (Fr(2), (12, 1, 2)), (Fr(3), (12, 1, 3)), (Fr(-6), (12, 1, 6)),
        (Fr(-1, 2), (-3, -4, 1)), (Fr(-1, 2), (-3, -4, 2)), (Fr(-3, 2), (-3, -4, 3)), (Fr(-3, 2), (-3, -4, 6)),
        (Fr(1), (-4, -3, 1)), (Fr(2), (-4, -3, 2)), (Fr(1), (-4, -3, 3)), (Fr(2), (-4, -3, 6))],
}
ROW3 = parse_row("4^2 8^1 12^-2 16^2")
THETA3 = parse_row("1^-6 2^15 4^-6")
THETA3_9 = parse_row("9^-6 18^15 36^-6")


def closed_forms(nmax=10000):
    """Check the closed formulas used for the sign against the exact coefficients, n <= nmax."""
    E = EtaCoeffs(4 * nmax + 8)
    a2 = E.coeffs(ROW2)
    chi12, chim4, chim3 = CHI[12][1], CHI[-4][1], CHI[-3][1]

    def T(m):  # sum_{e | m} chi_12(e)/e, m coprime to 6
        return sum(Fr(chi12(e), e) for e in divisors(m))
    bad = 0
    for n in range(2, nmax + 1):
        if n % 6 == 5:
            want = -(2 + chim4(n)) * n * T(n)
        elif n % 6 == 2:
            m, j = n // 2, 0
            while m % 2 == 0:
                m //= 2
                j += 1
            want = (2 ** (j + 2) - chi12(m)) * m * T(m)
        else:
            continue
        bad += want != a2[n]
    print(f"row 1^5 2^2 3^-3: closed formulas on n = 2, 5 mod 6 agree with a(n) for n <= {nmax}: {bad == 0}")
    # row 3: a(n) = -chi_8(N) (r3(N)/24 + r3(N/9)/8), N = 4n+1, n = 2 mod 3
    N3 = 4 * nmax + 1
    th = [0] * (N3 + 1)
    s = 0
    while s * s <= N3:
        th[s * s] += 1 if s == 0 else 2
        s += 1
    from flint import fmpz_poly
    t = fmpz_poly(th)
    r3 = (t * t * t).coeffs()[:N3 + 1]
    a3 = E.coeffs(parse_row("1^2 2^1 3^-2 4^2"))
    bad = 0
    for n in range(2, nmax + 1, 3):
        N = 4 * n + 1
        want = -CHI[8][1](N) * (Fr(int(r3[N]), 24) + (Fr(int(r3[N // 9]), 8) if N % 9 == 0 else 0))
        bad += want != a3[n]
    print(f"row 1^2 2^1 3^-2 4^2: a(n) = -chi_8(4n+1)(r3/24 + r3(./9)/8) for n = 2 mod 3, n <= {nmax}: {bad == 0}")


if __name__ == "__main__":
    for r in (2, 5):
        prove_identity(f"1^5 2^2 3^-3, n = {r} mod 6: G_r = Eisenstein combination", ROW2, 2, 6, r,
                       eis_cmp=EIS2[r], eis_char=12, eis_level=864)
    for R, s in ((9, 1), (21, -1)):
        prove_identity(f"1^2 2^1 3^-2 4^2, exponent 4n+1 = {R} mod 24: g_R = {-s}(Theta_R/24 + Theta9_R/8)",
                       ROW3, Fr(3, 2), 24, R, eta_cmp=[(Fr(-s, 24), THETA3), (Fr(-s, 8), THETA3_9)])
    closed_forms()
