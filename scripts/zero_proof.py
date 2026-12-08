"""Exact proof that a residue class of an eta quotient vanishes identically.

G(tau) = prod_d eta(d tau)^{e_d} = q^alpha F(q),  F = sum a(n) q^n,  weight w,  L = lcm of the d.
G_r(tau) = sum_{n = r mod P} a(n) q^{n+alpha} = (1/P) sum_j exp(-2 pi i j (r+alpha)/P) G(tau + j/P).

Group Gamma' = Gamma0(M) cap Gamma1(Q) with lcm(L, P^2) | M and P | Q | M.  For gamma in Gamma', gamma_j :=
T^{j/P} gamma T^{-j/P} lies in Gamma0(L) and G(gamma tau + j/P) = v(gamma_j) (c tau + d)^w G(tau + j/P), where v is the
eta-quotient multiplier (Apostol Thm 3.4).  chi_j(gamma) = v(gamma_j)/v(gamma) is a character of Gamma' (the automorphy
factors agree), so if chi_j = 1 on a generating set then G_r(gamma tau) = v(gamma)(c tau+d)^w G_r(tau) on Gamma'.

Then f = G_r^24 is a weakly holomorphic modular form of integral weight 24w on Gamma' with trivial multiplier
(v^24 = 1 because G^24 = prod Delta(d tau)^{e_d}).  If the principal part of G_r vanishes at every cusp of Gamma' and
a(n) = 0 for all n = r (mod P) with n + alpha <= max(0, w mu/12), mu = [SL2(Z):Gamma'], then G_r == 0:
F = prod over the mu cosets of f|gamma_i is a holomorphic level-1 form of weight 24 w mu with
ord_inf F >= ord_inf f > max(0, 2 w mu), hence F = 0 (valence formula), hence f = 0.

Principal part of G_r at a cusp a/c (c >= 1): for each j, a/c + j/P = m_j + h_j/k_j, and (see zero_cusps.py)
  G_r(a/c + i z'/c) = e^{2 pi i alpha a/c} z'^{-w} [ sum_lambda C_lambda e^{2 pi lambda / z'} + O(1) ],
  C_lambda = (1/P) sum_{j, t: mu_t c/k_j^2 = lambda} e^{-2 pi i j r/P} psi_{h_j,k_j} (k_j/c)^{-w} c_t e^{2 pi i Theta_t}.
Distinct lambda give distinct exponential rates along the vertical line, so C_lambda = 0 for all lambda is equivalent
to holomorphy of G_r at the cusp.  Each C_lambda is tested exactly (cyclotomic arithmetic, certify.cyclo_is_zero).

Usage: python -P zero_proof.py "row" pattern       (proves every '0' residue of the pattern, or reports why not)
"""
import sys
import time
from fractions import Fraction as Fr
from math import gcd
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from certify import cyclo_is_zero, sqrt_cyclo, squarefree_split  # noqa: E402
from signs import EtaCoeffs  # noqa: E402
from zuckerman import dedekind_s, principal_terms  # noqa: E402


def lcm(a, b):
    return a * b // gcd(a, b)


def parse_row(s):
    return tuple((int(t.split("^")[0]), int(t.split("^")[1])) for t in s.split())


def mmul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a * e + b * g, a * f + b * h, c * e + d * g, c * f + d * h)


def minv(x):
    a, b, c, d = x
    return (d, -b, -c, a)


S = (0, -1, 1, 0)
T = (1, 1, 0, 1)


def phi(n):
    r, m, p = n, n, 2
    while p * p <= m:
        if m % p == 0:
            while m % p == 0:
                m //= p
            r -= r // p
        p += 1
    if m > 1:
        r -= r // m
    return r


def index_gamma(M, Q):
    idx = M
    m, p = M, 2
    ps = []
    while p * p <= m:
        if m % p == 0:
            ps.append(p)
            while m % p == 0:
                m //= p
        p += 1
    if m > 1:
        ps.append(m)
    for p in ps:
        idx = idx * (p + 1) // p
    return idx * phi(Q)


class Group:
    """Gamma0(M) cap Gamma1(Q): right cosets Gamma' g <-> bottom row (c, d) mod M up to scaling by
    U = {u in (Z/M)^*, u = 1 mod Q}."""

    def __init__(self, M, Q):
        if M % Q:
            raise ValueError("Q must divide M")
        self.M, self.Q = M, Q
        self.U = [u for u in range(1, M + 1) if gcd(u, M) == 1 and (u - 1) % Q == 0]

    def canon(self, c, d):
        M = self.M
        return min(((u * c) % M, (u * d) % M) for u in self.U)

    def contains(self, g):
        a, b, c, d = g
        return c % self.M == 0 and (d - 1) % self.Q == 0

    def enumerate(self):
        start = self.canon(0, 1)
        rep = {start: (1, 0, 0, 1)}
        order = [start]
        gens = []
        act = {}
        i = 0
        while i < len(order):
            key = order[i]
            g = rep[key]
            for name, s in (("S", S), ("T", T)):
                gs = mmul(g, s)
                k2 = self.canon(gs[2], gs[3])
                act[(key, name)] = k2
                if k2 not in rep:
                    rep[k2] = gs
                    order.append(k2)
                else:
                    h = mmul(gs, minv(rep[k2]))
                    if h != (1, 0, 0, 1):
                        gens.append(h)
            i += 1
        self.rep, self.order, self.gens, self.act = rep, order, gens, act
        # cusp classes: orbits under right multiplication by T and by -I
        parent = {k: k for k in order}

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        for k in order:
            for k2 in (act[(k, "T")], self.canon(-k[0], -k[1])):
                ra, rb = find(k), find(k2)
                if ra != rb:
                    parent[ra] = rb
        classes = {}
        for k in order:
            classes.setdefault(find(k), []).append(k)
        self.cusps = []
        for members in classes.values():
            # prefer the representative with the smallest |c| for cheap computations
            best = min((rep[k] for k in members), key=lambda g: (abs(g[2]), abs(g[0])))
            a, b, c, d = best
            if c < 0:
                a, c = -a, -c
            self.cusps.append((a, c))
        return self


def chi_trivial(row, P, gens):
    """chi_j(gamma) = exp(pi i sum_d e_d [s(d0, c/d) - s(d0 - j c/P, c/d)]) for c > 0 (negate gamma if c < 0)."""
    for g in gens:
        a, b, c, d = g
        if c == 0:
            continue
        if c < 0:
            a, b, c, d = -a, -b, -c, -d
        for j in range(1, P):
            dj = d - j * c // P
            tot = Fr(0)
            for dd, e in row:
                C = c // dd
                tot += e * (dedekind_s(d % C, C) - dedekind_s(dj % C, C))
            if (tot / 2).denominator != 1:
                return False, (g, j, tot)
    return True, None


def cusp_terms(row, h, k):
    """psi_{h,k} as (rational X with real part sqrt(X), phase exponent in units of pi), principal terms."""
    X = Fr(1)
    arg = Fr(0)
    hp = []
    for d, e in row:
        g = gcd(d, k)
        hd, kd = (d * h // g) % (k // g), k // g
        arg += -e * dedekind_s(hd, kd)
        X *= Fr(d, g) ** (-e)  # ((d/g)^(-e/2))^2
        hdp = (-pow(hd, -1, kd)) % kd if kd > 1 else 0
        hp.append(Fr(hdp, kd))
    terms = []
    for mu, js, c in principal_terms(row, k):
        th = sum(j * x for j, x in zip(js, hp))
        terms.append((mu, c, 2 * th))  # phase e^{2 pi i th} = e^{pi i (2 th)}
    return X, arg, terms


def pp_zero_at(row, w2, P, r, a, c, cache):
    """Exact test: all principal coefficients C_lambda of G_r at the cusp a/c vanish.  w2 = 2w (integer)."""
    groups = {}
    for j in range(P):
        num, den = a * P + j * c, c * P
        g = gcd(num, den)
        k = den // g
        h = (num // g) % k
        key = (h, k)
        if key not in cache:
            cache[key] = cusp_terms(row, h, k)
        X, arg, terms = cache[key]
        for mu, cf, ph in terms:
            lam = mu * c / (k * k)
            # real factor: sqrt(X) * (k/c)^(-w) = sqrt(X * (k/c)^(-2w))
            R = X * Fr(k, c) ** (-w2)
            q, m = squarefree_split(R)
            phase = Fr(-2 * j * r, P) + arg + ph  # in units of pi
            groups.setdefault(lam, []).append((Fr(cf) * q, m, phase))
    for lam, lst in groups.items():
        terms = []
        for coef, m, phase in lst:
            sq, Msq = sqrt_cyclo(m)
            D = phase.denominator
            Mph = 2 * D
            eph = int((phase * D) % Mph)
            Mt = lcm(Msq, Mph)
            dct = {}
            for e, cc in sq.items():
                ee = (e * (Mt // Msq) + eph * (Mt // Mph)) % Mt
                dct[ee] = dct.get(ee, Fr(0)) + cc * coef
            terms.append((dct, Mt))
        if not cyclo_is_zero(terms):
            return False, lam
    return True, None


def candidate_groups(L, P):
    M0 = lcm(L, P * P)
    cands = []
    for t in (1, 2, 3, 4, 6, 8, 12, 24):
        M = M0 * t
        for u in (1, 2, 3, 4, 6, 8, 12, 24):
            Q = P * u
            if M % Q == 0 and (Q >= 3):
                cands.append((index_gamma(M, Q), M, Q))
    return sorted(set(cands))


def prove(rowstr, pattern, verbose=True, max_index=400000):
    row = parse_row(rowstr)
    P = len(pattern)
    zeros = [r for r, ch in enumerate(pattern) if ch == "0"]
    w2 = sum(e for _, e in row)
    w = Fr(w2, 2)
    alpha = Fr(sum(d * e for d, e in row), 24)
    L = 1
    for d, _ in row:
        L = lcm(L, d)
    t0 = time.time()
    grp = None
    for idx, M, Q in candidate_groups(L, P):
        if idx > max_index:
            break
        G = Group(M, Q).enumerate()
        if len(G.order) != idx:
            raise RuntimeError(f"coset count {len(G.order)} != index {idx}")
        if not all(G.contains(g) for g in G.gens):
            raise RuntimeError("a Schreier generator is not in Gamma'")
        ok, info = chi_trivial(row, P, G.gens)
        if verbose:
            print(f"  Gamma0({M}) cap Gamma1({Q}): index {idx}, {len(G.gens)} Schreier generators, "
                  f"{len(G.cusps)} cusp classes, translates share the multiplier: {ok}", flush=True)
        if ok:
            grp = G
            break
    if grp is None:
        return False, "no candidate group with trivial chi_j"
    mu = len(grp.order)
    bound = max(Fr(0), w * mu / 12)
    nmax = int(bound - alpha) + 1
    E = EtaCoeffs(max(nmax, 10))
    coeffs = E.coeffs(row)
    report = []
    allok = True
    for r in zeros:
        bad = [n for n in range(r, nmax + 1, P) if n + alpha <= bound and coeffs[n] != 0]
        cache = {}
        fail = None
        for a, c in grp.cusps:
            if c == 0:
                continue  # cusp infinity: handled by the coefficient check (exponents n + alpha < 0)
            ok, lam = pp_zero_at(row, w2, P, r, a, c, cache)
            if not ok:
                fail = (a, c, lam)
                break
        good = not bad and fail is None
        allok &= good
        report.append(f"r={r}: coefficients n+alpha <= {float(bound):.1f} zero: {not bad}; "
                      f"principal parts at all {len(grp.cusps)} cusps vanish: {fail is None}"
                      + (f" (first failure at cusp {fail[0]}/{fail[1]}, lambda={fail[2]})" if fail else ""))
    if verbose:
        for x in report:
            print("  " + x)
        print(f"  => {'PROVED' if allok else 'NOT PROVED'}  ({time.time() - t0:.1f}s)")
    return allok, (grp.M, grp.Q, mu, len(grp.cusps), report)


if __name__ == "__main__":
    print(sys.argv[1], sys.argv[2])
    prove(sys.argv[1], sys.argv[2])
