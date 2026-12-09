"""Sanity test (not part of any proof): Proposition 2.1 (eq. cuspexp) numerically, with mpmath,
for several rows and cusps h/k. Uses the same definitions as etaq.py (Dedekind sums, h_d', mu_j, c_j)."""
import sys
from fractions import Fraction as Fr
from math import gcd

import mpmath as mp

from common import low_priority, eta_power_series
from etaq import Quotient, dedekind

low_priority()
mp.mp.dps = 30
CS = {}


def F_direct(e, q, nterms=4000):
    val = mp.mpc(1)
    for d, x in e.items():
        p = mp.mpc(1)
        qd = q ** d
        qq = qd
        for _ in range(nterms):
            p *= (1 - qq)
            qq *= qd
            if abs(qq) < mp.mpf(10) ** -40:
                break
        val *= p ** x
    return val


def F_cusp(Q, h, k, z, jmax=400):
    e = Q.e
    w = Q.w
    psi = mp.mpc(1)
    Theta_parts = {}
    for d, x in e.items():
        g = gcd(d, k)
        hd, kd = d * h // g, k // g
        s = dedekind(hd, kd)
        psi *= mp.expjpi(-x * mp.mpf(s.numerator) / s.denominator) * (mp.mpf(d) / g) ** (-mp.mpf(x) / 2)
        hdp = 0 if kd == 1 else (-pow(hd, -1, kd)) % kd
        Theta_parts[d] = Fr(hdp, kd)
    pre = psi * z ** (-mp.mpf(w.numerator) / w.denominator) * mp.exp(2 * mp.pi * (mp.mpf(Q.alpha.numerator) / Q.alpha.denominator) * z / k)
    # sum over j: product over d of sum_{j_d} c_d(j_d) e^{2 pi i j_d h_d'/k_d} e^{-2 pi j_d g_d^2/(d k z)}
    tot = mp.mpc(1)
    for d, x in e.items():
        g = gcd(d, k)
        c = CS[(x, jmax)] if (x, jmax) in CS else CS.setdefault((x, jmax), eta_power_series(x, jmax))
        s = mp.mpc(0)
        for jd in range(jmax + 1):
            th = Theta_parts[d] * jd
            s += c[jd] * mp.expjpi(2 * mp.mpf(th.numerator) / th.denominator) * mp.exp(-2 * mp.pi * jd * g * g / (d * k * z))
        tot *= s
    D = Q.Delta(k)
    return pre * tot * mp.exp(2 * mp.pi * (mp.mpf(D.numerator) / D.denominator) / 24 / (k * z))


def main():
    rows = sys.argv[1:] or ["1^2 2^-2 3^4", "1^-1 2^4 3^-3 4^1", "1^3 2^2 3^-6 4^-9 5^-5", "2^3 3^-2 5^-3", "1^1 3^-3 5^-2"]
    worst = 0
    for sym in rows:
        Q = Quotient(sym)
        for k in range(1, 13):
            for h in range(k):
                if gcd(h, k) != 1:
                    continue
                for z in [mp.mpc(0.5, 0.15) / mp.sqrt(k), mp.mpc(0.5, -0.25) / mp.sqrt(k)]:
                    q = mp.exp(2j * mp.pi * (h + 1j * z) / k)
                    a = F_direct(Q.e, q)
                    b = F_cusp(Q, h, k, z)
                    rel = abs(a - b) / max(abs(a), mp.mpf(10) ** -30)
                    worst = max(worst, rel)
                    if rel > 1e-15:
                        print("MISMATCH", sym, h, k, z, a, b)
        print(sym, "ok, worst rel diff so far", mp.nstr(worst, 3))


if __name__ == "__main__":
    main()
