"""Independent implementation of the objects of Sections 2-5 of the paper
(written from writeup/sec/s2_cusps.tex ... s5_certificate.tex only).

Notation follows the paper:
  e_d, D, L, w, nu = 1 - w, alpha;  for k >= 1: g_d = gcd(d,k), Delta(k) = -sum e_d g_d^2/d,
  mu_j(k) = Delta(k)/24 - sum j_d g_d^2/d,  c_j = prod c_d(j_d) with sum c_d(j) x^j = (x;x)^{e_d},
  rho_k = prod (d/g_d)^{-e_d/2},  h_d = d h/g_d, k_d = k/g_d, h_d h_d' = -1 mod k_d,
  Theta_j(h,k) = sum j_d h_d'/k_d,  phi_{h,t}(n) = -sum e_d s(h_d,k_d) + 2 Theta_t(h,k) - 2 n h/k,
  K_{k,t}(n) = c_t rho_k sum_h exp(pi i phi_{h,t}(n)),
  Lambda_G(n) = sum_{(k,t) in G} (2 pi/k) mu_t^{nu/2} K_{k,t}(n).

Exact zero tests: elements of Q(zeta_N) represented as integer polynomials reduced modulo the
cyclotomic polynomial Phi_N (flint fmpz_poly). Square roots of rationals are written in Q(zeta_N)
with Gauss sums (Lemma 5.1 / lem:cyclo).
Numerics: Arb balls (python-flint), ctx.prec set by the caller.
"""
from fractions import Fraction as Fr
from functools import lru_cache
from math import gcd, isqrt

from flint import arb, acb, fmpq, fmpz_poly, ctx

from common import parse_row, lcm, eta_power_series


# ---------------------------------------------------------------- Dedekind sums (definition)
def _saw(x):
    # ((x)) for rational x
    if x.denominator == 1:
        return Fr(0)
    return x - (x.numerator // x.denominator) - Fr(1, 2)


@lru_cache(maxsize=None)
def dedekind(h, k):
    """s(h,k) = sum_{r=1}^{k-1} ((r/k)) ((h r/k)), straight from the definition."""
    h %= k
    s = Fr(0)
    for r in range(1, k):
        s += _saw(Fr(r, k)) * _saw(Fr(h * r, k))
    return s


def arb_q(x):
    return arb(fmpq(x.numerator, x.denominator))


# ---------------------------------------------------------------- cyclotomic exact arithmetic
@lru_cache(maxsize=None)
def cyclo(N):
    return fmpz_poly.cyclotomic(N)


def poly_from_exps(exps_coeffs, N):
    """sum c X^{e mod N} as fmpz_poly (dict e->c), reduced mod Phi_N."""
    co = [0] * N
    for ex, c in exps_coeffs:
        co[ex % N] += c
    p = fmpz_poly(co)
    return p % cyclo(N)


def legendre(b, p):
    t = pow(b, (p - 1) // 2, p)
    return -1 if t == p - 1 else t


def prime_factors(n):
    ps = []
    p = 2
    while p * p <= n:
        if n % p == 0:
            ps.append(p)
            while n % p == 0:
                n //= p
        p += 1
    if n > 1:
        ps.append(n)
    return ps


def squarefree_decomp(n):
    """n = f^2 * m with m squarefree; returns (f, m)."""
    f, m = 1, 1
    p = 2
    while p * p <= n:
        e = 0
        while n % p == 0:
            n //= p
            e += 1
        f *= p ** (e // 2)
        if e % 2:
            m *= p
        p += 1
    m *= n
    return f, m


def sqrt_level(m):
    """least N with sqrt(m) in Q(zeta_N) via the representation used below (m squarefree)."""
    N = 1
    for p in prime_factors(m):
        if p == 2:
            N = lcm(N, 8)
        elif p % 4 == 1:
            N = lcm(N, p)
        else:
            N = lcm(N, 4 * p)
    return N


def sqrt_poly(m, N):
    """sqrt(m) (m squarefree) as polynomial in zeta_N, reduced mod Phi_N; requires sqrt_level(m) | N."""
    res = fmpz_poly([1])
    for p in prime_factors(m):
        if p == 2:
            q = poly_from_exps([(N // 8, 1), (7 * N // 8, 1)], N)
        else:
            terms = [(b * N // p, legendre(b, p)) for b in range(1, p)]
            if p % 4 == 3:
                # sqrt(p) = -i * g_p, -i = zeta_4^3
                terms = [(ex + 3 * N // 4, c) for ex, c in terms]
            q = poly_from_exps(terms, N)
        res = (res * q) % cyclo(N)
    return res


def rat_sqrt(q):
    """sqrt(q) for positive rational q as (u, m) with u rational, m squarefree: sqrt(q) = u sqrt(m)."""
    q = Fr(q)
    a, b = q.numerator, q.denominator
    f, m = squarefree_decomp(a * b)
    return Fr(f, b), m


# ---------------------------------------------------------------- the eta quotient
class Quotient:
    def __init__(self, sym, K0=60, series_len=64):
        self.sym = sym
        self.e = parse_row(sym)
        self.D = list(self.e)
        L = 1
        for d in self.D:
            L = lcm(L, d)
        self.L = L
        self.w = Fr(sum(self.e.values()), 2)
        self.nu = 1 - self.w
        self.alpha = Fr(sum(d * x for d, x in self.e.items()), 24)
        self.K0 = K0
        self.cser = {d: eta_power_series(x, series_len) for d, x in self.e.items()}
        self.series_len = series_len
        self.divL = [g for g in range(1, L + 1) if L % g == 0]
        self.princ = {g: self._principal(g) for g in self.divL}   # g -> list of (j, mu, c)
        self._terms = None
        self._phase_cache = {}

    # ---- Section 2
    def gd(self, g):
        return {d: gcd(d, g) for d in self.D}

    def Delta(self, k):
        return -sum(Fr(x * gcd(d, k) ** 2, d) for d, x in self.e.items())

    def rho_sq(self, k):
        """rho_k^2 = prod (d/g_d)^{-e_d} (rational)."""
        r = Fr(1)
        for d, x in self.e.items():
            r *= Fr(d, gcd(d, k)) ** (-x)
        return r

    def rho(self, k):
        return arb_q(self.rho_sq(k)).sqrt()

    def _principal(self, g):
        """all j with mu_j(g) > 0: list of (j tuple, mu, c_j)."""
        top = self.Delta(g) / 24
        out = []
        D = self.D
        wts = [Fr(gcd(d, g) ** 2, d) for d in D]

        def rec(i, j, mu):
            if i == len(D):
                c = 1
                for dd, jj in zip(D, j):
                    c *= self.cser[dd][jj]
                out.append((tuple(j), mu, c))
                return
            jd = 0
            while mu - jd * wts[i] > 0:
                assert jd < self.series_len, "series too short"
                rec(i + 1, j + [jd], mu - jd * wts[i])
                jd += 1

        if top > 0:
            rec(0, [], top)
        return out

    def mu_j(self, j, k):
        return self.Delta(k) / 24 - sum(jj * Fr(gcd(d, k) ** 2, d) for d, jj in zip(self.D, j))

    # ---- the set T (k <= K0, principal, c != 0)
    def terms(self):
        if self._terms is None:
            T = []
            for k in range(1, self.K0 + 1):
                g = gcd(k, self.L)
                for j, mu, c in self.princ[g]:
                    assert mu == self.mu_j(j, k)
                    if c != 0:
                        T.append(Term(self, k, j, mu, c))
            self._terms = T
        return self._terms

    def groups(self):
        """groups of equal rate, sorted by decreasing rate: list of (rate^2, [terms])."""
        by = {}
        for t in self.terms():
            by.setdefault(t.rate2, []).append(t)
        return sorted(by.items(), key=lambda kv: -kv[0])

    # ---- phases
    def base_phases(self, k):
        """for each h in (Z/k)^*: (h, base = -sum e_d s(h_d,k_d), [h_d'/k_d for d in D])."""
        if k in self._phase_cache:
            return self._phase_cache[k]
        out = []
        for h in range(k):
            if gcd(h, k) != 1:
                continue
            base = Fr(0)
            th = []
            for d, x in self.e.items():
                gd_ = gcd(d, k)
                hd, kd = d * h // gd_, k // gd_
                base -= x * dedekind(hd, kd)
                if kd == 1:
                    hdp = 0
                else:
                    hdp = (-pow(hd, -1, kd)) % kd
                    assert (hd * hdp + 1) % kd == 0
                th.append(Fr(hdp, kd))
            out.append((h, base, th))
        self._phase_cache[k] = out
        return out


class Term:
    """a principal term (k, t) with t = j vector."""

    def __init__(self, Q, k, j, mu, c):
        self.Q, self.k, self.j, self.mu, self.c = Q, k, j, mu, c
        self.rate2 = mu / (k * k)
        self.ah = []   # (h, a_h) with phi_{h,t}(n) = a_h - 2 n h / k
        for h, base, th in Q.base_phases(k):
            a = base + 2 * sum(jj * t for jj, t in zip(j, th))
            self.ah.append((h, a))
        self._num = None
        self._zero = {}

    def label(self):
        return f"k={self.k},mu={self.mu},j=" + "".join(str(x) for x in self.j)

    def phases(self, n):
        k = self.k
        return [a - Fr(2 * n * h, k) for h, a in self.ah]

    # numeric K_{k,t}(n) for all n mod k
    def Knum(self):
        if self._num is None:
            k = self.k
            E = [acb.exp_pi_i(acb(arb_q(a))) for h, a in self.ah]
            W = [acb.exp_pi_i(acb(arb_q(Fr(-2 * m, k)))) for m in range(k)]
            pref = arb(self.c) * self.Q.rho(k)
            vals = []
            for n in range(k):
                s = acb(0)
                for (h, a), Eh in zip(self.ah, E):
                    s += Eh * W[(n * h) % k]
                vals.append(s * pref)
            self._num = vals
        return self._num

    def exact_sum_zero(self, n):
        """is sum_h exp(pi i phi_{h,t}(n)) == 0 ?  (exact, cyclotomic)"""
        n %= self.k
        if n in self._zero:
            return self._zero[n]
        ph = self.phases(n)
        den = 1
        for p in ph:
            den = lcm(den, p.denominator)
        N = 2 * den
        exps = [((p * N / 2).numerator % N, 1) for p in ph]
        for p in ph:
            assert (p * N / 2).denominator == 1
        z = poly_from_exps(exps, N).is_zero()
        self._zero[n] = z
        return z

    def is_zero_at(self, n):
        """K_{k,t}(n) == 0 ?  numeric ball first (nonzero if it excludes 0), exact otherwise."""
        v = self.Knum()[n % self.k]
        if not v.contains(0):
            return False
        return self.exact_sum_zero(n)

    def vanishes_on(self, M, r):
        """K_{k,t}(n) = 0 for all n = r mod M  <=>  for all n mod k with n = r mod gcd(M,k)."""
        k = self.k
        g = gcd(M, k)
        return all(self.is_zero_at(n) for n in range(k) if (n - r) % g == 0)

    def Kmax_on(self, M, r):
        k = self.k
        g = gcd(M, k)
        m = None
        for n in range(k):
            if (n - r) % g == 0:
                a = abs(self.Knum()[n])
                m = a if m is None else m.max(a)
        return m

    def weight_factor(self):
        """(2 pi/k) mu^{nu/2} as an arb ball."""
        nu = self.Q.nu
        return 2 * arb.pi() / self.k * arb_q(self.mu) ** arb_q(nu / 2)


def Lambda_fresh(terms, n):
    """Lambda_G(n) recomputed at the CURRENT ctx.prec, without caches (used for high-precision sanity tests)."""
    s = acb(0)
    for t in terms:
        k = t.k
        tot = acb(0)
        for h, a in t.ah:
            tot += acb.exp_pi_i(acb(arb_q(a - Fr(2 * n * h, k))))
        K = tot * arb(t.c) * arb_q(t.Q.rho_sq(k)).sqrt()
        s += 2 * arb.pi() / k * arb_q(t.mu) ** arb_q(t.Q.nu / 2) * K
    return s


def Lambda_num(terms, n):
    s = acb(0)
    for t in terms:
        s += t.weight_factor() * t.Knum()[n % t.k]
    return s


def Lambda_exact_zero(terms, n):
    """exact test Lambda_G(n) == 0 via eq. (Lambdaexact):
    Lambda/(2 pi R^nu) = sum k^{nu-1} rho_k c_t sum_h exp(pi i phi), with k^{nu-1} rho_k = sqrt(rational)."""
    if not terms:
        return True
    Q = terms[0].Q
    items = []
    N = 1
    for t in terms:
        q = Fr(t.k) ** (-2 * Q.w) * Q.rho_sq(t.k)     # (k^{nu-1} rho_k)^2, nu-1 = -w
        u, m = rat_sqrt(q)
        ph = t.phases(n)
        den = 1
        for p in ph:
            den = lcm(den, p.denominator)
        N = lcm(N, 2 * den)
        N = lcm(N, sqrt_level(m))
        items.append((u * t.c, m, ph))
    common_den = 1
    for u, m, ph in items:
        common_den = lcm(common_den, u.denominator)
    total = fmpz_poly([0])
    for u, m, ph in items:
        U = int(u * common_den)
        exps = []
        for p in ph:
            x = p * N / 2
            assert x.denominator == 1
            exps.append((x.numerator % N, 1))
        S = poly_from_exps(exps, N)
        total = (total + U * ((S * sqrt_poly(m, N)) % cyclo(N))) % cyclo(N)
    return total.is_zero()


# ---------------------------------------------------------------- self tests
def _selftest():
    ctx.prec = 128
    # Dedekind sum reciprocity
    for k in range(2, 30):
        for h in range(1, 30):
            if gcd(h, k) == 1:
                lhs = dedekind(h, k) + dedekind(k, h)
                rhs = Fr(-1, 4) + Fr(1, 12) * (Fr(h, k) + Fr(1, h * k) + Fr(k, h))
                assert lhs == rhs, (h, k)
    # sqrt polys numerically
    for m in [2, 3, 5, 6, 7, 10, 11, 13, 15, 30, 35, 105, 210]:
        N = sqrt_level(m) * 3
        p = sqrt_poly(m, N)
        z = acb.exp_pi_i(acb(arb_q(Fr(2, N))))
        val = sum((acb(int(c)) * z ** i for i, c in enumerate(p.coeffs())), acb(0))
        assert abs(val - arb(m).sqrt()) < 1e-30, (m, val)
    print("selftest ok")


if __name__ == "__main__":
    _selftest()
