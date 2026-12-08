"""Review 6 scratch: pointwise test of the whole certificate chain of RowNeg against exact coefficients.
For every subclass (M, r2, gi, Lambda) of a row and every n = r2 (mod M), n <= nmax, with N = n + alpha >= s kreq^2:
    E(n) := |a(n) - N^{-nu/2} Lambda I_{w-1}(x)| * N^{nu/2} sqrt(2 pi x) e^{-x} / |Lambda|
must be <= T(N) := sum coef x^b e^{-beta x} (RowNeg.f_terms), and if x >= 1 and ell(x) > 0 also
    E(n) / ell(x) < 1 whenever T(N)/ell(x) < 1 (then sgn a(n) = sgn Lambda).
Also records max E/T (how tight the chain is) and the actual sign agreement.
Everything at high precision (Lambda and Kloosterman sums recomputed at PREC bits).
Usage: python -P chain_test.py PREC nmax r s "row" pattern ["row" pattern ...]"""
import sys
from fractions import Fraction as Fr
from math import gcd
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "scripts"))
from flint import arb, ctx  # noqa: E402

import certify  # noqa: E402
from certify import A  # noqa: E402
from certify_neg_finite import RowNeg  # noqa: E402
from signs import EtaCoeffs, parse_row  # noqa: E402


def run(rowstr, pattern, nmax, r, s):
    rw = RowNeg(rowstr, 60, r, s)
    coeffs = EtaCoeffs(nmax).coeffs(parse_row(rowstr))
    P = len(pattern)
    nu = A(rw.nu)
    worst = 0.0
    nviol = 0
    ntest = 0
    nsign = 0
    for res in range(P):
        if pattern[res] == "0":
            continue
        for M, r2, gi, lam in rw.subclasses(P, res):
            terms = rw.f_terms(M, r2, gi, lam)
            ks = sorted({t["k"] for t in rw.groups[gi][1]})
            kreq = max(ks)
            for gj in range(gi):
                for t in rw.groups[gj][1]:
                    if not rw.vanishes_on(t, M, r2):
                        kreq = max(kreq, t["k"])
            R = A(rw.groups[gi][0]).sqrt()
            for n in range(r2, nmax + 1, M):
                N = n + rw.alpha
                if N < s * kreq * kreq:
                    continue
                NA = A(N)
                x = 4 * certify.PI * R * NA.sqrt()
                main = NA ** (-nu / 2) * lam * x.bessel_i(A(rw.w - 1))
                E = abs(A(coeffs[n]) - main) * NA ** (nu / 2) * (2 * certify.PI * x).sqrt() * (-x).exp() / abs(lam)
                T = sum((c * x ** b * (-be * x).exp() for c, b, be in terms), arb(0))
                ntest += 1
                ratio = E / T
                if not ratio < 1:
                    nviol += 1
                    if nviol < 5:
                        print("  VIOLATION", rowstr, n, M, r2, E, T)
                rv = float(ratio.mid())
                if rv > worst:
                    worst = rv
                    wn = (n, M, r2, float(x.mid()))
                if x >= 1:
                    el = rw.ell(x)
                    if el > 0 and (T / el) < 1:
                        # certified point: sign must agree
                        sg = 1 if coeffs[n] > 0 else (-1 if coeffs[n] < 0 else 0)
                        if sg != (1 if lam > 0 else -1):
                            print("  SIGN CONTRADICTION", rowstr, n)
                            nviol += 1
                        nsign += 1
    print(f"{rowstr:28s} {pattern:14s} w={str(rw.w):6s} tested={ntest} certified-points={nsign} "
          f"max E/T={worst:.3e} at (n,M,r2,x)={wn if worst else None} violations={nviol}", flush=True)
    return nviol


if __name__ == "__main__":
    prec = int(sys.argv[1])
    nmax = int(sys.argv[2])
    r, s = Fr(sys.argv[3]), Fr(sys.argv[4])
    ctx.prec = prec
    certify.PI = arb.pi()
    args = sys.argv[5:]
    tot = 0
    for i in range(0, len(args), 2):
        tot += run(args[i], args[i + 1], nmax, r, s)
    print("total violations:", tot)
