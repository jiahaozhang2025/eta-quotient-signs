"""Experiment (floating point, not a proof): principal parts of the dissection component
G_r(tau) = sum_{n = r mod P} a(n) q^(n+alpha) = (1/P) sum_j e^(-2 pi i j (r+alpha)/P) G(tau + j/P),  G = q^alpha F,
at cusps rho = a/c.  Near rho, with tau = a/c + i z'/c, and rho + j/P = m_j + h_j/k_j (reduced):
  G(h/k + i z/k) = e^(2 pi i alpha h/k) psi_{h,k} z^(-w) sum_t c_t e^(2 pi i Theta_t) e^(2 pi mu_t/(k z))   (principal part)
  z_j = (k_j / c) z'
so the principal part of G_r at rho is
  (1/P) e^(2 pi i alpha a/c) sum_j e^(-2 pi i j r/P) psi_{h_j,k_j} (k_j/c)^(-w) z'^(-w) sum_t c_t e^(2 pi i Theta_t) exp(2 pi (mu_t c/k_j^2)/z').
If G_r == 0 then for every rho and every exponent lambda = mu_t c / k_j^2 > 0 the coefficient sum must vanish.
Usage: python -P zero_cusps.py "row" P r cmax
"""
import cmath
import sys
from fractions import Fraction as Fr
from math import gcd, pi
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from zuckerman import dedekind_s, principal_terms  # noqa: E402


def parse_row(s):
    return tuple((int(t.split("^")[0]), int(t.split("^")[1])) for t in s.split())


def cusp_data(row, h, k):
    """psi_{h,k} (complex) and list of (mu, coefficient incl. Theta phase)."""
    arg = Fr(0)
    realc = 1.0
    hp = []
    for d, e in row:
        g = gcd(d, k)
        hd, kd = (d * h // g) % (k // g), k // g
        arg += -e * dedekind_s(hd, kd)
        realc *= (d / g) ** (-e / 2)
        hdp = (-pow(hd, -1, kd)) % kd if kd > 1 else 0
        hp.append(Fr(hdp, kd))
    psi = realc * cmath.exp(1j * pi * float(arg % 2))
    out = []
    for mu, js, c in principal_terms(row, k):
        th = sum(j * x for j, x in zip(js, hp))
        out.append((mu, c * cmath.exp(2j * pi * float(th % 1))))
    return psi, out


def check(row, P, r, cmax):
    w = Fr(sum(e for _, e in row), 2)
    worst = 0.0
    nonzero = []
    for c in range(1, cmax + 1):
        for a in range(0, c):
            if gcd(a, c) != 1:
                continue
            coeff = {}
            scale = {}
            for j in range(P):
                num, den = a * P + j * c, c * P
                g = gcd(num, den)
                h, k = (num // g) % (den // g), den // g
                psi, terms = cusp_data(row, h, k)
                for mu, cf in terms:
                    lam = mu * c / (k * k)
                    v = cmath.exp(-2j * pi * j * r / P) * psi * (k / c) ** (-float(w)) * cf
                    coeff[lam] = coeff.get(lam, 0) + v
                    scale[lam] = scale.get(lam, 0) + abs(v)
            for lam, v in coeff.items():
                rel = abs(v) / scale[lam]
                worst = max(worst, rel if rel > 1e-9 else 0)
                if rel > 1e-9:
                    nonzero.append((a, c, lam, abs(v)))
    return worst, nonzero


if __name__ == "__main__":
    row = parse_row(sys.argv[1])
    P, r, cmax = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    worst, nz = check(row, P, r, cmax)
    print(f"{sys.argv[1]} P={P} r={r} cusps a/c with c<={cmax}: nonvanishing principal coefficients: {len(nz)}")
    for x in nz[:10]:
        print("   ", x)
