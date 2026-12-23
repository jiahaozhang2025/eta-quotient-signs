"""Certificate for the sign pattern of an eta quotient of weight w <= -1/2 (no zero residues).

F(q) = prod_d (q^d;q^d)^(e_d) = sum a(n) q^n, weight w = sum e_d / 2 <= -1/2, nu = 1 - w >= 3/2,
alpha = sum d e_d / 24, N = n + alpha.

Exact formula (Zuckerman 1939, Thm 1; as stated in Bringmann-Han-Heim-Kane, Thm 2.2), with the principal parts
computed in zuckerman.py:
    a(n) = N^(-nu/2) * sum_{k>=1} sum_{j: mu_{k,j}>0} (2 pi / k) mu^(nu/2) I_nu(4 pi sqrt(mu N)/k) K_{k,j}(n),
    K_{k,j}(n) = c_j rho_k sum_{h mod k, (h,k)=1} exp(pi i phi_{h,j}(n)),   rho_k = prod_d (d/g)^(-e_d/2),
    phi = -sum_d e_d s(h_d,k_d) + 2 sum_d j_d h_d'/k_d - 2 n h/k     (s = Dedekind sum; h_d h_d' = -1 mod k_d).
The formula converges absolutely for nu > 1 (trivial bound |K| <= phi(k) rho_k |c_j|).

Certificate, for each residue r mod P with listed sign s (no listed zeros in this script):
  1. Split n = r (mod P) into subclasses n = r2 (mod M2).  On each subclass, the main group G = the fastest
     group of tied terms (equal mu/k^2) whose combined value Lambda = sum_G (2pi/k) mu^(nu/2) K(r2) is nonzero;
     every faster group vanishes identically on the subclass (exact test: a sum of roots of unity reduced modulo a
     cyclotomic polynomial).  Requires sgn Lambda = s.
  2. Bessel bounds (proved in ../proofs/method.md section 3, from DLMF 10.32.2, nu >= 1/2):
       (U)  I_nu(y) <= e^y / sqrt(2 pi y)                                         (y > 0)
       (U0) I_nu(y) <= (y/2)^nu e^y / Gamma(nu+1)                                 (y >= 0, nu >= 0)
       (L)  I_nu(x) >= e^x / sqrt(2 pi x) * ell(x0),  ell(x0) = (1 - 1/(2 sqrt x0))^(nu-1/2) P(nu+1/2, sqrt x0)
            for x >= x0 >= 1  (P = regularized lower incomplete gamma).
  3. With x = 4 pi R sqrt(N) (R = rate of G), |a(n) N^(nu/2) - Lambda I_nu(x)| <= Err(N) where Err collects
     (a) every term with k <= K0 slower than G (bounded by its max |K| on the subclass and (U)), and
     (b) every term with k > K0 (trivial bound, (U) for K0 < k < 4 pi sqrt(mu N), (U0) beyond).
     f(N) := Err(N) / (|Lambda| e^x ell(x0) / sqrt(2 pi x)) is a sum of terms A x^b e^(-beta x), beta > 0,
     each decreasing for x >= b/beta.  We find N0 with f(N0) < 1 and x(N0) >= all b/beta, x(N0) >= x0 = 1.
  4. Then sgn a(n) = s for all n = r2 (mod M2) with n + alpha >= N0; smaller n are checked exactly.

Usage: python -P certify.py "row" "pattern" [K0]
"""
import sys
from fractions import Fraction as Fr
from functools import lru_cache
from math import gcd, isqrt, lcm
from pathlib import Path

import flint
from flint import acb, arb, fmpq_poly, fmpz_poly

sys.path.insert(0, str(Path(__file__).resolve().parent))
from zuckerman import dedekind_s, delta, principal_terms  # noqa: E402

flint.ctx.prec = 200
PI = arb.pi()


def A(x):
    """Exact rational -> arb."""
    x = Fr(x)
    return arb(x.numerator) / x.denominator


def parse_row(s):
    return tuple((int(t.split("^")[0]), int(t.split("^")[1])) for t in s.split())


@lru_cache(maxsize=None)
def cyclo(m):
    return fmpz_poly.cyclotomic(m)


def exact_zero(phis):
    """Is sum_h exp(pi i phi_h) == 0 exactly?  phis: list of Fractions."""
    if not phis:
        return True
    D = 1
    for p in phis:
        D = lcm(D, p.denominator)
    m = 2 * D  # exp(pi i a/D) = zeta_{2D}^a
    coeffs = [0] * m
    for p in phis:
        a = (p * D) % m
        assert a.denominator == 1
        coeffs[int(a)] += 1
    poly = fmpz_poly(coeffs)
    return (poly % cyclo(m)) == 0


def squarefree_split(x):
    """Positive Fraction x -> (q, m) with sqrt(x) = q sqrt(m), q rational, m squarefree integer."""
    x = Fr(x)
    a = x.numerator * x.denominator  # sqrt(n/d) = sqrt(n d)/d
    q = Fr(1, x.denominator)
    m = 1
    p = 2
    while p * p <= a:
        while a % (p * p) == 0:
            a //= p * p
            q *= p
        if a % p == 0:
            a //= p
            m *= p
        p += 1
    m *= a
    return q, m


def legendre(a, p):
    t = pow(a % p, (p - 1) // 2, p)
    return -1 if t == p - 1 else t


def sqrt_cyclo(m):
    """sqrt(m) (m squarefree >= 1) as (dict exponent -> rational coefficient, modulus M): sum c_e zeta_M^e.
    Odd p: Gauss sum g_p = sum (a/p) zeta_p^a = sqrt(p) if p = 1 (mod 4), i sqrt(p) if p = 3 (mod 4)
    (Gauss's sign theorem); sqrt(2) = zeta_8 + zeta_8^(-1)."""
    ps = [p for p in range(2, m + 1) if m % p == 0 and all(p % q for q in range(2, isqrt(p) + 1))]
    M = 4
    for p in ps:
        M = lcm(M, 8 if p == 2 else p)
    elem = {0: Fr(1)}

    def mul(a, b):
        out = {}
        for e1, c1 in a.items():
            for e2, c2 in b.items():
                e = (e1 + e2) % M
                out[e] = out.get(e, Fr(0)) + c1 * c2
        return out

    for p in ps:
        if p == 2:
            f = {M // 8: Fr(1), (7 * M // 8) % M: Fr(1)}
        else:
            f = {}
            for a in range(1, p):
                e = (a * (M // p)) % M
                f[e] = f.get(e, Fr(0)) + legendre(a, p)
            if p % 4 == 3:  # g_p = i sqrt(p)  =>  sqrt(p) = -i g_p = zeta_4^3 g_p
                f = mul(f, {(3 * M // 4) % M: Fr(1)})
        elem = mul(elem, f)
    return elem, M


def cyclo_is_zero(terms):
    """terms: list of (dict exponent -> Fraction, modulus).  Is the sum zero in C?"""
    M = 1
    for _, m in terms:
        M = lcm(M, m)
    coeffs = [Fr(0)] * M
    for d, m in terms:
        for e, c in d.items():
            coeffs[(e * (M // m)) % M] += c
    if all(c == 0 for c in coeffs):
        return True
    den = 1
    for c in coeffs:
        den = lcm(den, c.denominator)
    poly = fmpz_poly([int(c * den) for c in coeffs])
    return (poly % cyclo(M)) == 0


class Row:
    def __init__(self, s, K0=60):
        if isinstance(K0, bool) or not isinstance(K0, int) or K0 < 1:
            raise ValueError("K0 must be a positive integer")
        self.s = s
        self.row = parse_row(s)
        self.w = Fr(sum(e for _, e in self.row), 2)
        self.nu = 1 - self.w
        self.alpha = Fr(sum(d * e for d, e in self.row), 24)
        self.L = lcm(*[d for d, _ in self.row])
        self.K0 = K0
        self.terms = []  # explicit terms k <= K0
        for k in range(1, K0 + 1):
            pts = principal_terms(self.row, k)
            if not pts:
                continue
            hdat = []
            for h in range(k):
                if gcd(h, k) != 1:
                    continue
                base = Fr(0)
                hp = []
                for d, e in self.row:
                    g = gcd(d, k)
                    hd, kd = (d * h // g) % (k // g), k // g
                    base += -e * dedekind_s(hd, kd)
                    hdp = (-pow(hd, -1, kd)) % kd if kd > 1 else 0
                    hp.append(Fr(hdp, kd))
                hdat.append((h, base, hp))
            rho = arb(1)
            for d, e in self.row:
                g = gcd(d, k)
                rho *= A(Fr(d, g)) ** (A(-e) / 2)
            # exact form of k^(nu-1) * rho_k as q * sqrt(m) (for exact tests of tied combinations)
            rad = Fr(1)
            qq = Fr(1)
            nu1 = 1 - self.w - 1  # nu - 1
            qq *= Fr(k) ** int(nu1 // 1)
            if nu1 % 1:
                rad *= k
            for d, e in self.row:
                g = gcd(d, k)
                b = Fr(d, g)
                # b^(-e/2)
                qq *= b ** (-(e // 2)) if e % 2 == 0 else b ** (-(e - 1) // 2)
                if e % 2:
                    rad /= b
            q2, m2 = squarefree_split(rad)
            exact_w = (qq * q2, m2)
            for mu, js, c in pts:
                phis0 = [base + 2 * sum(j * x for j, x in zip(js, hp)) for h, base, hp in hdat]
                hs = [h for h, _, _ in hdat]
                self.terms.append({"k": k, "mu": mu, "js": js, "c": c, "rho": rho, "phis0": phis0, "hs": hs,
                                   "key": mu / (k * k), "K": {}, "Z": {}, "exact_w": exact_w})
        # groups of equal rate, fastest first
        self.terms.sort(key=lambda t: -t["key"])
        self.groups = []
        for t in self.terms:
            if self.groups and self.groups[-1][0] == t["key"]:
                self.groups[-1][1].append(t)
            else:
                self.groups.append((t["key"], [t]))
        # tail data: classes by gcd(k, L)
        self.tail = []
        for c in [c for c in range(1, self.L + 1) if self.L % c == 0]:
            pts = principal_terms(self.row, c)  # depends on k only through gcd(k, d) = gcd(c, d)
            rho = arb(1)
            for d, e in self.row:
                g = gcd(d, c)
                rho *= A(Fr(d, g)) ** (A(-e) / 2)
            for mu, js, cc in pts:
                self.tail.append((mu, abs(cc), rho))
        self.mu_max = max(mu for mu, _, _ in self.tail)

    # --- Kloosterman sums -------------------------------------------------------------------------
    def phis(self, t, r):
        k = t["k"]
        return [p - Fr(2 * r * h, k) for p, h in zip(t["phis0"], t["hs"])]

    def K(self, t, r):
        r %= t["k"]
        if r not in t["K"]:
            s = acb(0)
            for p in self.phis(t, r):
                s += acb(A(p)).exp_pi_i()
            t["K"][r] = s * t["c"] * t["rho"]
        return t["K"][r]

    def is_zero(self, t, r):
        r %= t["k"]
        if r not in t["Z"]:
            v = self.K(t, r)
            if not v.contains(0):
                t["Z"][r] = False
            else:
                t["Z"][r] = exact_zero(self.phis(t, r))
                if not t["Z"][r]:
                    raise RuntimeError(f"cannot decide sign: k={t['k']} r={r} ball {v}")
        return t["Z"][r]

    def vanishes_on(self, t, M, r):
        g = gcd(M, t["k"])
        return all(self.is_zero(t, s) for s in range(r % g, t["k"], g))

    def group_zero(self, ts, r):
        """Exact test: sum_t k^(nu-1) rho_k c_t sum_h exp(pi i phi) == 0 (tied terms share (mu/k^2)^(nu/2))."""
        parts = []
        for t in ts:
            q, m = t["exact_w"]
            sq, Msq = sqrt_cyclo(m)
            phis = self.phis(t, r % t["k"])
            D = 1
            for p in phis:
                D = lcm(D, p.denominator)
            Mt = lcm(2 * D, Msq)
            d = {}
            for p in phis:  # exp(pi i p) = zeta_{2D}^(p D)
                e = int((p * D) % (2 * D)) * (Mt // (2 * D))
                for e2, c2 in sq.items():
                    ee = (e + e2 * (Mt // Msq)) % Mt
                    d[ee] = d.get(ee, Fr(0)) + q * t["c"] * c2
            parts.append((d, Mt))
        return cyclo_is_zero(parts)

    def wf(self, t):
        return 2 * PI / t["k"] * A(t["mu"]) ** (A(self.nu) / 2)

    # --- main-term selection ------------------------------------------------------------------------
    def subclasses(self, P, r):
        """List of (M, r2, group index, Lambda as arb) covering n = r (mod P)."""
        out = []

        def decide(M, r0, gi):
            if gi == len(self.groups):
                out.append((M, r0, None, arb(0)))
                return
            ts = [t for t in self.groups[gi][1] if not self.vanishes_on(t, M, r0)]
            if not ts:
                decide(M, r0, gi + 1)
                return
            M2 = lcm(M, *[t["k"] for t in ts])
            for r2 in range(r0, M2, M):
                lam = sum((self.wf(t) * self.K(t, r2).real for t in ts), arb(0))
                if lam > 0 or lam < 0:
                    out.append((M2, r2, gi, lam))
                elif self.group_zero(ts, r2):
                    decide(M2, r2, gi + 1)
                else:
                    raise RuntimeError(f"undecided combined main term at {r2} mod {M2}")

        decide(P, r, 0)
        return out

    # --- error ratio f(N) ---------------------------------------------------------------------------
    def f_terms(self, M, r2, gi, lam):
        """Return list of (coef, b, beta): f(N) <= sum coef * x^b * exp(-beta x), x = 4 pi R sqrt(N),
        excluding the 1/ell(x0) factor (applied later).  coef/beta are arb."""
        R2 = self.groups[gi][0]  # mu/k^2 of main group
        R = A(R2).sqrt()
        L0 = abs(lam)
        out = []
        # (a) slower explicit terms
        for gj in range(gi + 1, len(self.groups)):
            for t in self.groups[gj][1]:
                if self.vanishes_on(t, M, r2):
                    continue
                g = gcd(M, t["k"])
                # rigorous max over residues: fold the upper endpoints (Python max() on overlapping
                # balls may return a ball whose upper end is below the true maximum)
                Kmax = arb(0)
                for s in range(r2 % g, t["k"], g):
                    u = abs(self.K(t, s)).upper()
                    if u > Kmax:
                        Kmax = u
                lamt = (A(t["key"]) / A(R2)).sqrt()  # rate ratio < 1
                coef = self.wf(t) * Kmax / L0 * lamt ** arb(-0.5)
                out.append((coef, arb(0), 1 - lamt))
        # (b) tail k > K0, every class term (mu, |c|, rho), summed over all k > K0
        for mu, cabs, rho in self.tail:
            Amu = 2 * PI * A(mu) ** (A(self.nu) / 2) * rho * cabs  # (2pi/k) mu^(nu/2) * k * rho |c| (phi(k)<=k)
            sm = A(mu).sqrt()
            lam_tail = sm / ((self.K0 + 1) * R)
            if not lam_tail < 1:
                raise RuntimeError("K0 too small: tail rate not below main rate")
            # 4 pi sqrt(mu N) = (sm/R) x.  Middle range count <= (sm/R) x + 1, each <= e^{lam_tail x}/sqrt(2 pi)
            # normalized by sqrt(2 pi x) e^-x / L0:
            c1 = Amu / L0  # times sqrt(x) * ((sm/R) x + 1) * e^{-(1-lam_tail) x}
            out.append((c1 * sm / R, arb(1.5), 1 - lam_tail))
            out.append((c1, arb(0.5), 1 - lam_tail))
            # far range: e * [2^-nu + 2^-nu * 4 pi sqrt(mu N)/(nu-1)] / Gamma(nu+1), normalized by sqrt(2pi x) e^-x/L0
            nu = A(self.nu)
            g1 = arb(2) ** (-nu) / (nu + 1).gamma() * arb(1).exp()
            c2 = Amu / L0 * (2 * PI).sqrt() * g1
            out.append((c2, arb(0.5), arb(1)))
            out.append((c2 * sm / R / (nu - 1), arb(1.5), arb(1)))
        return out

    def ell(self, x0):
        nu = A(self.nu)
        s = x0.sqrt()
        Preg = s.gamma_lower(nu + arb(0.5), regularized=1)  # python-flint: z.gamma_lower(a) = P(a, z)
        return (1 - 1 / (2 * s)) ** (nu - arb(0.5)) * Preg

    def N0_for(self, terms, R):
        """Smallest integer N0 (search) with f(N0) < 1 and monotonicity, f evaluated with ell(x(N0))."""
        def ok(N):
            x = 4 * PI * R * arb(N).sqrt()
            if not x >= 1:
                return False
            for coef, b, beta in terms:
                if not x * beta >= b:
                    return False
            el = self.ell(x)
            tot = arb(0)
            for coef, b, beta in terms:
                tot += coef * x ** b * (-beta * x).exp()
            return (tot / el) < 1
        hi = 1
        while not ok(hi):
            hi *= 2
            if hi > 10 ** 12:
                return None
        lo = hi // 2
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if ok(mid):
                hi = mid
            else:
                lo = mid
        return hi


def certify(s, pattern, K0=60, verbose=True):
    rw = Row(s, K0)
    if rw.nu <= 1:
        raise ValueError("weight must be <= -1/2")
    P = len(pattern)
    want = {"+": 1, "-": -1}
    worst = 0
    report = []
    for r in range(P):
        sgn = pattern[r]
        if sgn == "0":
            raise ValueError("zero residues are not handled here")
        for M, r2, gi, lam in rw.subclasses(P, r):
            if gi is None:
                raise RuntimeError(f"no exponential term on {r2} mod {M}")
            if (lam > 0) != (want[sgn] > 0):
                report.append(f"CONFLICT r={r}: {r2} mod {M} main sign {'+' if lam > 0 else '-'} vs listed {sgn}")
                worst = None
                continue
            R = A(rw.groups[gi][0]).sqrt()
            terms = rw.f_terms(M, r2, gi, lam)
            N0 = rw.N0_for(terms, R)
            ks = sorted({t["k"] for t in rw.groups[gi][1]})
            report.append(f"r={r}: n={r2} mod {M}: main k={ks} Lambda={lam.mid().str(6)} N0={N0}")
            if N0 is None or worst is None:
                worst = None
            else:
                worst = max(worst, N0)
    nmax = None if worst is None else int(-(-(Fr(worst) - rw.alpha) // 1))  # n >= N0 - alpha
    if verbose:
        print(s, pattern, f"w={rw.w} nu={rw.nu} alpha={rw.alpha}")
        for line in report:
            print("  ", line)
        print("  => asymptotic part proved for n >=", nmax)
    return nmax, report


if __name__ == "__main__":
    K0 = int(sys.argv[3]) if len(sys.argv) > 3 else 60
    certify(sys.argv[1], sys.argv[2], K0)
