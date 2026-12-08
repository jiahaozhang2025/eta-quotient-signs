"""Certified sign patterns for eta quotients of weight w >= 0 (finite Farey dissection; see proofs/method_pos.md).

a(n) = sum_{k <= Q} sum_{t principal} K_{k,t}(n) (2 pi / k) (mu_t/N)^{(1-w)/2} I_{w-1}(4 pi sqrt(mu_t N)/k) + E,
|E| <= E_P + E_R, with Q = floor(sqrt(N/s)), circle radius exp(-2 pi rho), rho = r/N.
  E_P: completion of each principal arc integral to a Hankel loop (two horizontal rays),
  E_R: non-principal part of the cusp expansion on the arcs.
No exact (infinite) formula is used, so this does not depend on Zuckerman's theorem.

The main-term selection (groups, exact cancellation tests, subclasses) is reused from certify.Row.

Usage: python -P certify_pos.py "row" pattern [K0] [r] [s]
"""
import sys
from fractions import Fraction as Fr
from math import gcd
from pathlib import Path

from flint import arb

sys.path.insert(0, str(Path(__file__).resolve().parent))
import certify  # noqa: E402
from certify import A, Row  # noqa: E402
from zuckerman import principal_terms, series_power  # noqa: E402


def f_bessel_upper_const(w):
    """C_w with I_{w-1}(y) <= C_w e^y / sqrt(2 pi y) for all y > 0 (method_pos.md, Lemma B)."""
    if w == Fr(1, 2):
        return arb(2)        # I_{-1/2}(y) = sqrt(2/(pi y)) cosh y
    if w == 1:
        return certify.PI / 2  # I_0
    return arb(1)            # order w-1 >= 1/2, or w = 0 (I_{-1} = I_1): bound (U)


class RowPos(Row):
    def __init__(self, s, K0=60, r=Fr(1, 4), sp=Fr(1)):
        super().__init__(s, K0)
        if self.w < 0:
            raise ValueError("weight must be >= 0")
        self.r = Fr(r)
        self.sp = Fr(sp)
        self.Cw = f_bessel_upper_const(self.w)
        self._prep_classes()

    # --- class data (depend on k only through g = gcd(k, L)) --------------------------------------------
    def _prep_classes(self):
        r, sp = A(self.r), A(self.sp)
        PI = certify.PI
        self.m_decay = r * sp / (r * r + sp * sp)  # Re(1/z)/k >= m on every arc
        grow = (2 * PI * r).exp() - 1
        self.Smax = arb(0)
        self.Bmax = arb(0)
        for g in [c for c in range(1, self.L + 1) if self.L % c == 0]:
            rho = arb(1)
            for d, e in self.row:
                gd = gcd(d, g)
                rho *= A(Fr(d, gd)) ** (A(-e) / 2)
            pts = principal_terms(self.row, g)
            # S(g) = sum_principal rho |c| [1 + e^{8 pi mu r/s}(e^{2 pi r} - 1)]
            S = arb(0)
            for mu, js, c in pts:
                S += rho * abs(c) * (1 + (8 * PI * A(mu) * r / sp).exp() * grow)
            if S.upper() > self.Smax:  # fold upper endpoints (rigorous max of balls)
                self.Smax = S.upper()
            # B'(g) = sum_{mu_t <= 0} |c_t| e^{2 pi m mu_t}
            Bp = self._nonprincipal_bound(g, pts)
            val = rho * Bp
            if val.upper() > self.Bmax:
                self.Bmax = val.upper()

    def _nonprincipal_bound(self, g, pts):
        """sum over j-tuples with mu = Delta/24 - J <= 0 of |c| exp(2 pi m mu), via coefficientwise majorants."""
        PI = certify.PI
        D24 = -sum(Fr(e * gcd(d, g) ** 2, d) for d, e in self.row) / 24
        m = self.m_decay
        prod = arb(1)
        for d, e in self.row:
            wt = A(Fr(gcd(d, g) ** 2, d))
            X = (-2 * PI * m * wt).exp()
            if not X < 1:
                raise RuntimeError("decay parameter too small")
            n1 = 400
            P = arb(1)
            Xn = arb(1)
            for _ in range(n1):
                Xn = Xn * X
                P = P * ((1 + Xn) if e > 0 else 1 / (1 - Xn))
            Xt = Xn * X  # X^(n1+1)
            tail = Xt / (1 - X) if e > 0 else Xt / ((1 - X) * (1 - Xt))
            prod *= (P * tail.exp()) ** abs(e)
        # subtract the principal tuples (J < Delta/24), which the majorant also contains with weight >= |c| X^J
        sub = arb(0)
        for mu, js, c in pts:
            J = D24 - mu
            sub += abs(c) * (-2 * PI * m * A(J)).exp()
        Bp = (2 * PI * m * A(D24)).exp() * (prod - sub)
        return Bp

    # --- Bessel lower bound for the main term I_{w-1}(x) >= e^x/sqrt(2 pi x) * ell(x0), x >= x0 ---------
    def ell(self, x0):
        w = self.w
        if w == Fr(1, 2):
            return arb(1)
        if w == 1:
            return (certify.PI * (x0 / 2).sqrt()).erf()
        nu = A(abs(w - 1))  # w = 0: I_{-1} = I_1
        s = x0.sqrt()
        Preg = s.gamma_lower(nu + arb(0.5), regularized=1)
        return (1 - 1 / (2 * s)) ** (nu - arb(0.5)) * Preg

    # --- error ratio --------------------------------------------------------------------------------
    def f_terms(self, M, r2, gi, lam):
        """f(N) <= sum coef * x^b * exp(-beta x) (before dividing by ell), x = 4 pi R sqrt(N).
        Normalization: main = N^{-nu/2} |Lambda| I_{w-1}(x) >= N^{-nu/2}|Lambda| ell e^x/sqrt(2 pi x)."""
        PI = certify.PI
        R2 = self.groups[gi][0]
        R = A(R2).sqrt()
        L0 = abs(lam)
        w = self.w
        nu = A(self.nu)
        Cw = self.Cw
        r, sp = A(self.r), A(self.sp)
        X1 = 1 / (4 * PI * R)  # X = sqrt(N) = X1 * x
        root2pi = (2 * PI).sqrt()
        out = []
        # (a) slower explicit principal terms, k <= K0
        for gj in range(gi + 1, len(self.groups)):
            for t in self.groups[gj][1]:
                if self.vanishes_on(t, M, r2):
                    continue
                g = gcd(M, t["k"])
                Kmax = arb(0)
                for s_ in range(r2 % g, t["k"], g):
                    u = abs(self.K(t, s_)).upper()
                    if u > Kmax:
                        Kmax = u
                lamt = (A(t["key"]) / A(R2)).sqrt()
                out.append((self.wf(t) * Kmax * Cw / L0 * lamt ** arb(-0.5), arb(0), 1 - lamt))
        # (b) principal terms with K0 < k <= Q: per class, count <= Q <= X/sqrt(s), each <= f(lam x) + f(ylow)
        for mu, cabs, rho in self.tail:
            sm = A(mu).sqrt()
            lam_t = sm / ((self.K0 + 1) * R)
            if not lam_t < 1:
                raise RuntimeError("K0 too small: tail rate not below main rate")
            ylow = 4 * PI * (A(mu) * sp).sqrt()
            fy = ylow.exp() / (2 * PI * ylow).sqrt()
            c1 = 2 * PI * rho * cabs * A(mu) ** (nu / 2) * Cw / (L0 * sp.sqrt()) * X1
            out.append((c1 * lam_t ** arb(-0.5), arb(1), 1 - lam_t))
            out.append((c1 * fy * root2pi, arb(1.5), arb(1)))
        # common normalization of polynomial errors: E * N^{nu/2} sqrt(2 pi x) e^{-x} / L0
        # E * X^{nu} * root2pi * x^{1/2} e^{-x} / L0 ;  a term const * X^a  ->  const * X1^a * x^(a+1/2) e^{-x}
        def poly(const, a):
            a = a if isinstance(a, arb) else A(a)
            out.append((const * root2pi / L0 * X1 ** a, a + arb(0.5), arb(1)))
        # (c) E_P <= (2Q)^w/(pi N) * Smax * Q(Q+1)/2,  Q <= X/sqrt(s): times X^{nu} = X^{1-w}
        #     = Smax 2^w s^{-w/2}/(2 pi) * (X^2/s + X/sqrt(s)) * X^{w-2} * X^{1-w} = ... * (X/s + 1/sqrt(s))
        KP = self.Smax * arb(2) ** A(w) * sp ** (-A(w) / 2) / (2 * PI)
        poly(KP / sp, 1)
        poly(KP / sp.sqrt(), 0)
        # (d) E_R <= e^{2 pi r} Bmax * T_w(X);  normalized: times X^{1-w}
        KR = (2 * PI * r).exp() * self.Bmax
        if w == 0:
            poly(KR * 2, 1)
        elif w < 1:
            wa = A(w)
            poly(KR * 2 / (1 - wa) * sp ** (-wa / 2), 1)       # 2 (X/sqrt s)^w/(1-w) * X^{1-w}
            poly(KR * 2 / (1 - wa), 1 - wa)                    # 2/(1-w) * X^{1-w}
        elif w == 1:
            # T <= 2 (X/sqrt s) log(2 X sqrt(s)/r + 1) <= 2 (X/sqrt s) * 2 sqrt(2 sqrt(s) X / r)
            poly(KR * 4 / sp.sqrt() * (2 * sp.sqrt() / r).sqrt(), arb(1.5))
        else:
            wa = A(w)
            cw = PI.sqrt() * ((wa - 1) / 2).gamma() / (wa / 2).gamma()
            base = KR * cw * r ** (1 - wa)  # times X^{w-1} * sum_{k<=Q} k^{1-w}
            if w < 2:
                poly(base * sp ** (-(2 - wa) / 2) / (2 - wa), 1)
            elif w == 2:
                poly(base, 1)                                 # 1
                poly(base * 2 * sp ** arb(-0.25), arb(1.5))   # log Q <= 2 sqrt(Q) <= 2 (X/sqrt s)^{1/2}
            else:
                poly(base * (1 + 1 / (wa - 2)), wa - 1)
        return out

    def N0_for(self, terms, R, kmain=1):
        sp = A(self.sp)

        def ok(N):
            if not arb(N) / sp >= kmain * kmain:  # main group must lie in the Farey sum (Q >= k)
                return False
            x = 4 * certify.PI * R * arb(N).sqrt()
            if not x >= 1:
                return False
            for coef, b, beta in terms:
                if not x * beta >= b:
                    return False
            el = self.ell(x)
            if not el > 0:
                return False
            tot = arb(0)
            for coef, b, beta in terms:
                tot += coef * x ** b * (-beta * x).exp()
            return (tot / el) < 1
        hi = 1
        while not ok(hi):
            hi *= 2
            if hi > 10 ** 14:
                return None
        lo = hi // 2
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if ok(mid):
                hi = mid
            else:
                lo = mid
        return hi


def certify_pos(s, pattern, K0=60, r=Fr(1, 4), sp=Fr(1), verbose=True):
    rw = RowPos(s, K0, r, sp)
    P = len(pattern)
    want = {"+": 1, "-": -1}
    worst = 0
    report = []
    for res in range(P):
        sgn = pattern[res]
        if sgn == "0":
            report.append(f"r={res}: zero residue (handled by zero_proof.py)")
            continue
        for M, r2, gi, lam in rw.subclasses(P, res):
            if gi is None:
                report.append(f"r={res}: no exponential term on {r2} mod {M}")
                worst = None
                continue
            if (lam > 0) != (want[sgn] > 0):
                report.append(f"CONFLICT r={res}: {r2} mod {M} main sign {'+' if lam > 0 else '-'} vs listed {sgn}")
                worst = None
                continue
            R = A(rw.groups[gi][0]).sqrt()
            terms = rw.f_terms(M, r2, gi, lam)
            ks = sorted({t["k"] for t in rw.groups[gi][1]})
            # every arc that carries a main-group term, or a faster-group term that cancels only as a group
            # (not termwise) on this subclass, must lie in the Farey sum: N >= s k^2 (review 3, finding 1)
            kreq = max(ks)
            for gj in range(gi):
                for t in rw.groups[gj][1]:
                    if not rw.vanishes_on(t, M, r2):
                        kreq = max(kreq, t["k"])
            N0 = rw.N0_for(terms, R, kmain=kreq)
            report.append(f"r={res}: n={r2} mod {M}: main k={ks} (k needed in sum <= {kreq}) Lambda={lam.mid().str(6)} N0={N0}")
            if N0 is None or worst is None:
                worst = None
            else:
                worst = max(worst, N0)
    nmax = None if worst is None else int(-(-(Fr(worst) - rw.alpha) // 1))
    if verbose:
        print(s, pattern, f"w={rw.w} alpha={rw.alpha} r={rw.r} s={rw.sp} Smax={rw.Smax.mid().str(4)} "
                          f"Bmax={rw.Bmax.mid().str(4)}")
        for line in report:
            print("  ", line)
        print("  => asymptotic part proved for n >=", nmax)
    return nmax, report


if __name__ == "__main__":
    K0 = int(sys.argv[3]) if len(sys.argv) > 3 else 60
    r = Fr(sys.argv[4]) if len(sys.argv) > 4 else Fr(1, 4)
    sp = Fr(sys.argv[5]) if len(sys.argv) > 5 else Fr(1)
    certify_pos(sys.argv[1], sys.argv[2], K0, r, sp)
