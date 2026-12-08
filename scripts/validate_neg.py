"""Numerical check of the finite-Farey formula for weight w < 0 (method_neg_finite.md):
|a(n) - S_Q(n)| <= E_P + E_R, where S_Q(n) = sum_{k<=Q} sum_t N^{-nu/2} wf(t) K_{k,t}(n) I_{w-1}(4 pi sqrt(mu N)/k)
with the NEGATIVE-order Bessel function I_{w-1}.  Also prints the same sum with I_{1-w} (Zuckerman's order) for
comparison.  Not part of the proof."""
import sys
from fractions import Fraction as Fr
from math import isqrt
from pathlib import Path

from flint import arb, ctx

sys.path.insert(0, str(Path(__file__).resolve().parent))
ctx.prec = 300
import certify  # noqa: E402
certify.PI = arb.pi()
from certify import A  # noqa: E402
from certify_neg_finite import RowNeg  # noqa: E402
from signs import EtaCoeffs, parse_row  # noqa: E402

ctx.prec = 500  # certify.py sets 200 bits on import; a(n) reaches 10^70 here, so raise it again
certify.PI = arb.pi()


def check(s, ns, r=Fr(1, 4), sp=Fr(1)):
    coeffs = EtaCoeffs(max(ns) + 5).coeffs(parse_row(s))
    for n in ns:
        rw0 = RowNeg(s, 1, r, sp)
        N = n + rw0.alpha
        Q = isqrt(int(N / sp))
        while Fr(Q + 1) ** 2 <= N / sp:
            Q += 1
        while Fr(Q) ** 2 > N / sp:
            Q -= 1
        rw = RowNeg(s, Q, r, sp)
        w = rw.w
        nu = A(rw.nu)
        NA = A(N)
        S = arb(0)
        S_z = arb(0)
        for t in rw.terms:
            y = 4 * certify.PI * (A(t["mu"]) * NA).sqrt() / t["k"]
            base = NA ** (-nu / 2) * rw.wf(t) * rw.K(t, n).real
            S += base * y.bessel_i(A(w - 1))
            S_z += base * y.bessel_i(A(1 - w))
        PI = certify.PI
        EP = NA ** (-A(rw.a) / 2) / (PI * NA) * rw.Smax * A(Q) * (Q + 1) / 2
        ER = (2 * PI * A(r)).exp() * rw.Bmax * 2 * A(Q) / (Q + 1) * rw.Zfac * NA ** (-A(rw.a) / 2)
        err = abs(A(coeffs[n]) - S)
        err_z = abs(A(coeffs[n]) - S_z)
        assert err.rad() < (EP + ER).mid() / 100, "precision too low"
        print(f"{s:22s} w={str(w):5s} n={n:5d} Q={Q:3d} a(n)={float(coeffs[n]):+.4e} "
              f"|a-S|={float(err.mid()):.3e} bound={float((EP + ER).mid()):.3e} "
              f"ratio={float((err / (EP + ER)).mid()):.2e}  (with I_(1-w): |a-S|={float(err_z.mid()):.3e})")
        assert err < EP + ER, "bound violated"


if __name__ == "__main__":
    for s in sys.argv[1:]:
        check(s, [20, 100, 400, 1500])
