"""Consistency check of certify.py against exact coefficients (not part of the proof).

For each certified row and each subclass (M, r2, main group G), at sample n in the subclass:
  main(n)  = Lambda * I_nu(x) * N^(-nu/2)                  (Arb, x = 4 pi R sqrt N)
  err(n)   = Err(N) * N^(-nu/2)   with Err(N) = |Lambda| e^x/sqrt(2 pi x) * sum coef x^b e^(-beta x)
must satisfy |a(n) - main(n)| <= err(n) (the certificate's bound, valid for every N > 0), and the relative
error |a(n) - main(n)| / |a(n)| should be small for large n.  A missing or mis-normalized term would show up here.
"""
import csv
import sys
from fractions import Fraction as Fr
from pathlib import Path

import flint
from flint import arb

sys.path.insert(0, str(Path(__file__).resolve().parent))
from certify import A, PI, Row  # noqa: E402
from signs import EtaCoeffs  # noqa: E402

DATA = Path(__file__).resolve().parent.parent / "data"
NMAX = 10000


def main():
    global PI
    flint.ctx.prec = 1200  # a(n) has up to ~150 digits; the error bound can be ~1e-80 of it
    import certify
    certify.PI = PI = arb.pi()  # the module constant was computed at 200 bits
    rows = list(csv.DictReader(open(DATA / "certify_w_neg.csv")))
    only = sys.argv[1:]
    E = EtaCoeffs(NMAX)
    worst_ratio = 0
    bad = 0
    for r in rows:
        if only and r["row"] not in only:
            continue
        rw = Row(r["row"])
        a = E.coeffs(rw.row)
        P = len(r["pattern"])
        nu = A(rw.nu)
        for res in range(P):
            for M, r2, gi, lam in rw.subclasses(P, res):
                R = A(rw.groups[gi][0]).sqrt()
                terms = rw.f_terms(M, r2, gi, lam)
                samples = [n for n in (r2 + M * t for t in (1, 3, 10, 30, 100, 300, 1000, 3000)) if 1 <= n <= NMAX]
                samples = sorted(set(samples + [n for n in range(NMAX - 2 * M, NMAX + 1) if n % M == r2][:1]))
                for n in samples:
                    N = arb(n) + A(rw.alpha)
                    x = 4 * PI * R * N.sqrt()
                    main_ = lam * x.bessel_i(nu)
                    errb = abs(lam) * x.exp() / (2 * PI * x).sqrt() * sum(
                        (c * x ** b * (-be * x).exp() for c, b, be in terms), arb(0))
                    scale = N ** (nu / 2)
                    diff = abs(arb(a[n]) * scale - main_)
                    ratio = diff / errb
                    if not ratio < 1:
                        bad += 1
                        print("VIOLATION", r["row"], n, "diff", diff.str(5), "err", errb.str(5))
                    worst_ratio = max(worst_ratio, float(ratio.upper()))
                    if n == samples[-1] and n > 5000:
                        rel = diff / abs(arb(a[n]) * scale)
                        if not rel < 0.5:
                            print("  large relative error", r["row"], n, rel.str(5))
    print("violations:", bad, " worst |a-main|/Err:", worst_ratio)


if __name__ == "__main__":
    main()
