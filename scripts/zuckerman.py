"""Circle-method main terms for F(q) = prod_d (q^d;q^d)_inf^(e_d) = sum a(n) q^n.

Transformation (Apostol, Modular Functions and Dirichlet Series, Thm 5.1; Rademacher):
  P(q) := 1/(q;q)_inf,  q = exp(2 pi i (h + i z)/k),  gcd(h,k)=1, Re z > 0, h h' = -1 (mod k):
  P(q) = omega(h,k) z^(1/2) exp(pi (1/z - z) / (12 k)) P(q1),   q1 = exp(2 pi i (h' + i/z)/k),
  omega(h,k) = exp(pi i s(h,k)),  s = Dedekind sum.
For q^d: q^d = exp(2 pi i (h_d + i z_d)/k_d) with g = gcd(d,k), h_d = d h/g, k_d = k/g, z_d = d z/g.
Hence, with w = sum e_d / 2 (weight), S = sum d e_d, alpha = S/24, Delta(k) = -sum e_d g^2/d:
  F(q) = z^(-w) exp(pi Delta/(12 k z)) exp(pi S z/(12 k)) prod_d [omega(h_d,k_d)^(-e_d) (d/g)^(-e_d/2)]
         * prod_d P(q1_d)^(-e_d),   |q1_d| = exp(-2 pi g^2/(d k) Re(1/z)),
  q1_d = exp(2 pi i h_d'/k_d) exp(-2 pi g^2 / (d k z)).
Expanding prod_d P(q1_d)^(-e_d) = sum_j c_j prod_d q1_d^(j_d), the term j has exponent 2 pi mu/(k z) with
  mu = Delta/24 - sum_d j_d g^2/d.
Principal terms (mu > 0) give the main terms (standard circle-method integral):
  a(n) ~ sum_k sum_{j: mu>0} (2 pi / k) (mu/(n+alpha))^((1-w)/2) I_{1-w}(4 pi sqrt(mu (n+alpha)) / k) * K_{k,j}(n),
  K_{k,j}(n) = sum_{h mod k, (h,k)=1} psi_{h,k} c_j exp(2 pi i sum_d j_d h_d'/k_d) exp(-2 pi i n h/k),
  psi_{h,k} = prod_d omega(h_d,k_d)^(-e_d) (d/g)^(-e_d/2).
For w <= 0 the sum over all k is Zuckerman's exact formula (Zuckerman 1939; Bringmann-Ono for w = 0),
so summing to large k must reproduce the integers a(n): this is the check below.
For p(n) (row 1^-1) this is Rademacher's formula.
"""
import sys
from fractions import Fraction as Fr
from functools import lru_cache
from math import gcd

import mpmath as mp

mp.mp.dps = 40


def F2M(x):
    """Fraction -> mpf."""
    x = Fr(x)
    return mp.mpf(x.numerator) / x.denominator


@lru_cache(maxsize=None)
def dedekind_s(h, k):
    """s(h,k) = sum_{r=1}^{k-1} (r/k)((hr/k)) as an exact Fraction (reciprocity algorithm)."""
    h %= k
    if k == 1 or h == 0:
        return Fr(0)
    # reciprocity: s(h,k) + s(k,h) = (h/k + k/h + 1/(hk))/12 - 1/4
    return (Fr(h, k) + Fr(k, h) + Fr(1, h * k)) / 12 - Fr(1, 4) - dedekind_s(k % h, h)


def omega_arg(h, k):
    """omega(h,k) = exp(pi i s(h,k)); returns s(h,k) (so omega = exp(pi i * value))."""
    return dedekind_s(h, k)


def series_power(e, J):
    """Coefficients 0..J of P(x)^(-e) = (x;x)_inf^e (e may be negative)."""
    pent = [0] * (J + 1)
    pent[0] = 1
    m = 1
    while True:
        g1, g2 = m * (3 * m - 1) // 2, m * (3 * m + 1) // 2
        if g1 > J:
            break
        sgn = -1 if m % 2 else 1
        pent[g1] += sgn
        if g2 <= J:
            pent[g2] += sgn
        m += 1
    if e >= 0:
        base, times = pent, e
    else:
        # 1/(x;x) = partitions
        part = [0] * (J + 1)
        part[0] = 1
        for i in range(1, J + 1):
            for jj in range(i, J + 1):
                part[jj] += part[jj - i]
        base, times = part, -e
    out = [1] + [0] * J
    for _ in range(times):
        out = [sum(out[i] * base[t - i] for i in range(t + 1)) for t in range(J + 1)]
    return out


def delta(row, k):
    return -sum(Fr(e * gcd(d, k) ** 2, d) for d, e in row)


def principal_terms(row, k):
    """List of (mu, j-tuple, c_j) with mu > 0 for cusps with denominator k."""
    D = delta(row, k)
    if D <= 0:
        return []
    ds = [d for d, _ in row]
    es = [e for _, e in row]
    gs = [gcd(d, k) for d in ds]
    wts = [Fr(g * g, d) for g, d in zip(gs, ds)]
    top = D / 24
    maxj = [int(top / wt) + 1 for wt in wts]
    coeffs = [series_power(e, mj) for e, mj in zip(es, maxj)]
    out = []

    def rec(i, J, js, c):
        if i == len(ds):
            mu = top - J
            if mu > 0 and c != 0:
                out.append((mu, tuple(js), c))
            return
        j = 0
        while J + j * wts[i] < top:
            rec(i + 1, J + j * wts[i], js + [j], c * coeffs[i][j])
            j += 1

    rec(0, Fr(0), [], 1)
    return out


def kloosterman_data(row, k):
    """For each h (mod k) coprime to k: (psi_{h,k} as complex, list of h_d'/k_d phases per d)."""
    data = []
    for h in range(k):
        if gcd(h, k) != 1:
            continue
        arg = Fr(0)  # psi = exp(pi i arg) * real constant
        realc = mp.mpf(1)
        hp = []
        for d, e in row:
            g = gcd(d, k)
            hd, kd = (d * h // g) % (k // g), k // g
            arg += -e * omega_arg(hd, kd)
            realc *= F2M(Fr(d, g)) ** (mp.mpf(-e) / 2)
            hdp = (-pow(hd, -1, kd)) % kd if kd > 1 else 0
            hp.append(Fr(hdp, kd))
        data.append((h, arg, realc, hp))
    return data


def main_terms(row, n, kmax, kset=None, by_k=False):
    """Sum of principal-part terms over k <= kmax (or k in kset). Returns mp.mpf (or dict k -> value)."""
    w = Fr(sum(e for _, e in row), 2)
    alpha = Fr(sum(d * e for d, e in row), 24)
    N = mp.mpf(n) + F2M(alpha)
    res = {}
    for k in (kset if kset is not None else range(1, kmax + 1)):
        terms = principal_terms(row, k)
        if not terms:
            continue
        kd = kloosterman_data(row, k)
        tot = mp.mpf(0)
        for mu, js, c in terms:
            K = mp.mpc(0)
            for h, arg, realc, hp in kd:
                ph = arg + 2 * sum(j * x for j, x in zip(js, hp)) - Fr(2 * n * h, k)  # in units of pi
                K += realc * mp.expjpi(F2M(ph))
            # alpha part of the phase: exp(-2 pi i n h/k) uses n only (alpha enters through z)
            K *= c
            mu_ = F2M(mu)
            nu = 1 - F2M(w)
            tot += (2 * mp.pi / k) * (mu_ / N) ** (nu / 2) * mp.besseli(nu, 4 * mp.pi * mp.sqrt(mu_ * N) / k) * K.real
            if abs(K.imag) > mp.mpf(10) ** (-20) * (1 + abs(K.real)):
                print(f"  warning: imaginary Kloosterman part k={k} j={js}: {K}", file=sys.stderr)
        res[k] = tot
    return res if by_k else sum(res.values())


if __name__ == "__main__":
    sys.path.insert(0, __import__("os").path.dirname(__file__))
    from signs import EtaCoeffs, parse_row

    kmax = int(sys.argv[1])
    for s in sys.argv[2:]:
        row = parse_row(s)
        E = EtaCoeffs(400)
        a = E.coeffs(row)
        print(s, " weight", Fr(sum(e for _, e in row), 2))
        for n in (1, 2, 3, 7, 50, 51, 52, 53, 200, 399):
            v = main_terms(row, n, kmax)
            print(f"   n={n:4d}  exact={a[n]:>40d}  main(k<={kmax})={mp.nstr(v, 25):>40s}  diff={mp.nstr(v - a[n], 5)}")
