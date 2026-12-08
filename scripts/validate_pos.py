"""Numerical check of the finite-Farey formula (method_pos.md): |a(n) - S_Q(n)| <= E_P + E_R, where
S_Q(n) = sum_{k<=Q} sum_t N^{-nu/2} wf(t) K_{k,t}(n) I_{w-1}(4 pi sqrt(mu N)/k).  Not part of the proof."""
import sys
from fractions import Fraction as Fr
from math import floor, isqrt
from pathlib import Path

from flint import arb, ctx

sys.path.insert(0, str(Path(__file__).resolve().parent))
ctx.prec = 300
import certify  # noqa: E402
certify.PI = arb.pi()
from certify import A  # noqa: E402
from certify_pos import RowPos  # noqa: E402
from signs import EtaCoeffs, parse_row  # noqa: E402


def check(s, ns, r=Fr(1, 4), sp=Fr(1)):
    coeffs = EtaCoeffs(max(ns) + 5).coeffs(parse_row(s))
    for n in ns:
        rw0 = RowPos(s, 1, r, sp)
        N = n + rw0.alpha
        Q = isqrt(int(N / sp))  # floor(sqrt(N/s)) up to rounding; verify
        while Fr(Q + 1) ** 2 <= N / sp:
            Q += 1
        while Fr(Q) ** 2 > N / sp:
            Q -= 1
        rw = RowPos(s, Q, r, sp)
        w = rw.w
        nu = A(rw.nu)
        NA = A(N)
        S = arb(0)
        for t in rw.terms:
            y = 4 * certify.PI * (A(t["mu"]) * NA).sqrt() / t["k"]
            S += NA ** (-nu / 2) * rw.wf(t) * rw.K(t, n).real * y.bessel_i(A(w - 1))
        PI = certify.PI
        wa = A(w)
        EP = (2 * A(Q)) ** wa / (PI * NA) * rw.Smax * A(Q) * (Q + 1) / 2
        rr = A(r)
        # T_w exactly as derived (before the cruder bounds used in f_terms)
        T = arb(0)
        for k in range(1, Q + 1):
            x0 = k * rr / NA
            Y = 1 / A(Q + 1)
            if w == 0:
                T += 2 * Y
            elif w < 1:
                T += 2 * Y ** (1 - wa) / (1 - wa)
            elif w == 1:
                T += 2 * (2 * Y / x0 + 1).log()
            else:
                T += x0 ** (1 - wa) * PI.sqrt() * ((wa - 1) / 2).gamma() / (wa / 2).gamma()
        ER = (2 * PI * rr).exp() * rw.Bmax * T
        err = abs(A(coeffs[n]) - S)
        print(f"{s:24s} w={str(w):4s} n={n:5d} Q={Q:3d} a(n)={float(coeffs[n]):+.4e} S={float(S.mid()):+.4e} "
              f"|a-S|={float(err.mid()):.3e} bound={float((EP + ER).mid()):.3e} ratio={float((err / (EP + ER)).mid()):.2e}")


if __name__ == "__main__":
    for s in sys.argv[1:]:
        check(s, [20, 100, 400, 1500])
