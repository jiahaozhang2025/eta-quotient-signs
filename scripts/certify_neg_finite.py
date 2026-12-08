"""Certified sign patterns for eta quotients of weight w <= -1/2 by the finite Farey dissection
(see proofs/method_neg_finite.md).  Nothing here uses Zuckerman's exact formula.

Same decomposition as certify_pos.py (proofs/method_pos.md):
a(n) = sum_{k <= Q} sum_{t principal} K_{k,t}(n) (2 pi / k) (mu_t/N)^{(1-w)/2} I_{w-1}(4 pi sqrt(mu_t N)/k) + E,
|E| <= E_P + E_R, Q = floor(sqrt(N/s)), circle radius exp(-2 pi rho), rho = r/N.
What changes for w = -a < 0:
  * |z^{-w}| = |z|^a is now unbounded on the horizontal Hankel rays (E_P) and small on the arcs (E_R);
  * the Bessel order w - 1 = -(1 + a) is negative: I_{w-1} = I_{1-w} + (2/pi) sin((1-w) pi) K_{1-w}
    (DLMF 10.27.2); for integer w the K term vanishes, for half-integer w it is explicit (DLMF 10.49.12).
The main-term selection (groups, exact cancellation tests, subclasses) is reused from certify.Row, the
non-principal majorant and the threshold search from certify_pos.RowPos.

Usage: python -P certify_neg_finite.py "row" pattern [K0] [r] [s]
"""
import sys
from fractions import Fraction as Fr
from math import factorial, gcd
from pathlib import Path

from flint import arb

sys.path.insert(0, str(Path(__file__).resolve().parent))
import certify  # noqa: E402
from certify import A, Row  # noqa: E402
from certify_pos import RowPos  # noqa: E402
from zuckerman import principal_terms  # noqa: E402


def kpoly(m, y):
    """P_m(y) = sum_{j=0}^m (m+j)! / (j! (m-j)!) (2y)^{-j}, so that K_{m+1/2}(y) = sqrt(pi/(2y)) e^{-y} P_m(y)
    (DLMF 10.49.12).  Every term is a positive multiple of y^{-j}, so P_m is decreasing in y > 0."""
    s = arb(0)
    for j in range(m + 1):
        s += arb(factorial(m + j)) / (factorial(j) * factorial(m - j)) / (2 * y) ** j
    return s


class RowNeg(RowPos):
    def __init__(self, s, K0=60, r=Fr(1, 4), sp=Fr(1)):
        Row.__init__(self, s, K0)
        if not self.w < 0:
            raise ValueError("weight must be < 0")
        self.r = Fr(r)
        self.sp = Fr(sp)
        self.a = -self.w                      # |z^{-w}| = |z|^a
        self.half = self.w.denominator == 2   # half-integral weight: K-term in I_{w-1}
        self.mK = int(self.nu - Fr(1, 2)) if self.half else None  # 1 - w = mK + 1/2
        # every Bessel argument used for a term in the Farey sum (k <= Q <= sqrt(N/s)) is >= 4 pi sqrt(mu s)
        mu_min = min(mu for mu, _, _ in self.tail)
        self.ymin = 4 * certify.PI * (A(mu_min) * A(self.sp)).sqrt()
        # |I_{w-1}(y)| <= Cw e^y/sqrt(2 pi y) for y >= ymin:
        #   I_{1-w}(y) <= e^y/sqrt(2 pi y) by (U) (order >= 3/2), and (2/pi) K_{mK+1/2}(y) = e^y/sqrt(2 pi y) *
        #   2 e^{-2y} P_mK(y), which is decreasing in y.
        if self.half:
            self.Cw = 1 + 2 * (-2 * self.ymin).exp() * kpoly(self.mK, self.ymin)
        else:
            self.Cw = arb(1)                  # I_{-n} = I_n
        self._prep_classes()

    # --- class data ---------------------------------------------------------------------------------
    def _prep_classes(self):
        PI = certify.PI
        r, sp, a = A(self.r), A(self.sp), A(self.a)
        self.m_decay = r * sp / (r * r + sp * sp)  # Re(1/z)/k >= m on every arc (method_pos.md section 3)
        grow = (2 * PI * r).exp() - 1
        # (u + y)^a <= ca (u^a + y^a) for u, y >= 0
        ca = arb(1) if self.a <= 1 else arb(2) ** (a - 1)
        # ray part Re z <= 0:  integral <= (1/A) ca (Gamma(a+1) A^{-a} + y2^a),  A >= 2 pi sqrt(s N), y2 < sqrt(s/N)
        self.D0 = ca * ((a + 1).gamma() * (2 * PI * sp.sqrt()) ** (-a) + sp ** (a / 2))
        # |z|^2 <= x0^2 + (Q+1)^{-2} <= (r^2/s + s)/N on the arcs and on the part 0 < Re z <= x0 of the rays
        self.Zfac = (r * r / sp + sp) ** (a / 2)
        self.Smax = arb(0)
        self.Bmax = arb(0)
        for g in [c for c in range(1, self.L + 1) if self.L % c == 0]:
            rho = arb(1)
            for d, e in self.row:
                gd = gcd(d, g)
                rho *= A(Fr(d, gd)) ** (A(-e) / 2)
            pts = principal_terms(self.row, g)
            # S'(g) = sum_principal rho |c| [D0 + Zfac e^{8 pi mu r/s}(e^{2 pi r} - 1)]
            S = arb(0)
            for mu, js, c in pts:
                S += rho * abs(c) * (self.D0 + self.Zfac * (8 * PI * A(mu) * r / sp).exp() * grow)
            if S.upper() > self.Smax:
                self.Smax = S.upper()
            Bp = self._nonprincipal_bound(g, pts)
            val = rho * Bp
            if val.upper() > self.Bmax:
                self.Bmax = val.upper()

    # --- Bessel lower bound for the main term: I_{w-1}(x) >= e^x/sqrt(2 pi x) * ell(x0) for x >= x0 >= 1 ----
    def ell(self, x0):
        nu = A(self.nu)  # 1 - w >= 3/2
        s = x0.sqrt()
        Preg = s.gamma_lower(nu + arb(0.5), regularized=1)
        el = (1 - 1 / (2 * s)) ** (nu - arb(0.5)) * Preg  # (L) for I_{1-w}
        if self.half:
            # subtract (2/pi) K_{1-w}(x) <= e^x/sqrt(2 pi x) * 2 e^{-2 x0} P_mK(x0)   (x >= x0)
            el -= 2 * (-2 * x0).exp() * kpoly(self.mK, x0)
        return el

    # --- error ratio --------------------------------------------------------------------------------
    def f_terms(self, M, r2, gi, lam):
        """f(N) <= sum coef * x^b * exp(-beta x) (before dividing by ell), x = 4 pi R sqrt(N).
        Normalization: main = N^{-nu/2} |Lambda| I_{w-1}(x) >= N^{-nu/2}|Lambda| ell e^x/sqrt(2 pi x)."""
        PI = certify.PI
        R2 = self.groups[gi][0]
        R = A(R2).sqrt()
        L0 = abs(lam)
        nu = A(self.nu)
        Cw = self.Cw
        r, sp = A(self.r), A(self.sp)
        X1 = 1 / (4 * PI * R)  # X = sqrt(N) = X1 * x
        root2pi = (2 * PI).sqrt()
        out = []
        # (a) slower explicit principal terms, k <= K0 (only those with k <= Q are present; the others only
        #     enlarge the bound)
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

        def poly(const, a):
            a = a if isinstance(a, arb) else A(a)
            out.append((const * root2pi / L0 * X1 ** a, a + arb(0.5), arb(1)))
        # (c) E_P <= N^{-a/2}/(pi N) * Smax' * Q(Q+1)/2 <= Smax'/(2 pi) X^{-a} (1/s + 1/(sqrt(s) X));
        #     normalized (times X^{nu} = X^{1+a}): Smax'/(2 pi) (X/s + 1/sqrt s)
        KP = self.Smax / (2 * PI)
        poly(KP / sp, 1)
        poly(KP / sp.sqrt(), 0)
        # (d) E_R <= e^{2 pi r} Bmax sum_{k<=Q} 2/(Q+1) (Zfac^2/N)^{a/2} <= 2 e^{2 pi r} Bmax Zfac X^{-a};
        #     normalized: 2 e^{2 pi r} Bmax Zfac X
        KR = (2 * PI * r).exp() * self.Bmax
        poly(KR * 2 * self.Zfac, 1)
        return out


def certify_neg(s, pattern, K0=60, r=Fr(1, 4), sp=Fr(1), verbose=True):
    rw = RowNeg(s, K0, r, sp)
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
            # arcs of the main group and of faster groups that cancel only as a group must lie in the Farey sum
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
        print(s, pattern, f"w={rw.w} alpha={rw.alpha} r={rw.r} s={rw.sp} Cw={rw.Cw.mid().str(4)} "
                          f"Smax={rw.Smax.mid().str(4)} Bmax={rw.Bmax.mid().str(4)}")
        for line in report:
            print("  ", line)
        print("  => asymptotic part proved for n >=", nmax)
    return nmax, report


if __name__ == "__main__":
    K0 = int(sys.argv[3]) if len(sys.argv) > 3 else 60
    r = Fr(sys.argv[4]) if len(sys.argv) > 4 else Fr(1, 4)
    sp = Fr(sys.argv[5]) if len(sys.argv) > 5 else Fr(1)
    certify_neg(sys.argv[1], sys.argv[2], K0, r, sp)
