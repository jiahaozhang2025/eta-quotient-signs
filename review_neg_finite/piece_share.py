"""Review 6 scratch: which piece of f_terms binds at N0 (outlier row, subclass n = 3 mod 12, r=1/2, s=2)."""
import sys
from fractions import Fraction as Fr
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import certify
from certify import A
from certify_neg_finite import RowNeg
from flint import arb
rw = RowNeg("1^3 2^2 3^-6 4^-9 5^-5", 60, Fr(1, 2), Fr(2))
for M, r2, gi, lam in rw.subclasses(12, 3):
    terms = rw.f_terms(M, r2, gi, lam)
    R = A(rw.groups[gi][0]).sqrt()
    N0 = rw.N0_for(terms, R, kmain=4)
    x = 4 * certify.PI * R * arb(N0).sqrt()
    el = rw.ell(x)
    nt = 2 * len(rw.tail)
    na = len(terms) - nt - 3
    vals = [float((c * x ** b * (-be * x).exp() / el).mid()) for c, b, be in terms]
    print("N0", N0, "x", float(x.mid()), "ell", float(el.mid()), "Cw", float(rw.Cw.mid()))
    print("(a) sum", sum(vals[:na]), "max single (a)", max(vals[:na]), "(b) sum", sum(vals[na:na + nt]), "E_P", sum(vals[na + nt:na + nt + 2]), "E_R", vals[-1])
