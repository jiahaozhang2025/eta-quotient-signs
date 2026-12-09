# Independent numerical check of eq. (T) and Proposition prop:cusp (paper sec 2).
import mpmath as mp
from fractions import Fraction as Fr
from math import gcd
import itertools, sys

mp.mp.dps = 30

def ded(h, k):
    h %= k
    s = Fr(0)
    for r in range(1, k):
        x = Fr(h * r, k)
        fx = x - (x.numerator // x.denominator)
        saw = 0 if fx == 0 else fx - Fr(1, 2)
        y = Fr(r, k)
        s += y * saw if True else 0
    # s(h,k) = sum_{r} ((r/k)) ((hr/k)); r/k in (0,1) so ((r/k)) = r/k - 1/2
    s = Fr(0)
    for r in range(1, k):
        a = Fr(r, k) - Fr(1, 2)
        x = Fr(h * r, k); fx = x - (x.numerator // x.denominator)
        b = 0 if fx == 0 else fx - Fr(1, 2)
        s += a * b
    return s

def qpoch(x, terms=4000):
    p = mp.mpf(1)
    xi = mp.mpf(1)
    p = mp.mpc(1)
    xi = mp.mpc(1)
    for i in range(1, terms):
        xi *= x
        p *= (1 - xi)
        if abs(xi) < mp.mpf(10) ** (-40):
            break
    return p

def check_T(h, k, z):
    hp = (-pow(h, -1, k)) % k if k > 1 else 0
    q = mp.exp(2j * mp.pi * (h + 1j * z) / k)
    q1 = mp.exp(2j * mp.pi * (hp + 1j / z) / k)
    lhs = 1 / qpoch(q)
    om = mp.exp(1j * mp.pi * mp.mpf(ded(h, k).numerator) / ded(h, k).denominator)
    rhs = om * mp.sqrt(z) * mp.exp(mp.pi / (12 * k) * (1 / z - z)) / qpoch(q1)
    return abs(lhs / rhs - 1)

for (h, k) in []:
    for z in [mp.mpc(0.3, 0.2), mp.mpc(0.5, -0.4), mp.mpc(1.1, 0.0)]:
        print("T", h, k, z, mp.nstr(check_T(h, k, z), 5))

# Prop cusp: F(q) = psi z^{-w} e^{2 pi alpha z/k} sum_j c_j e^{2 pi i Theta_j} exp(2 pi mu_j/(k z))
def coeffs_power(e, J):
    # coefficients of (x;x)^e up to x^J
    c = [0] * (J + 1); c[0] = 1
    base = [0] * (J + 1); base[0] = 1
    # (x;x)_inf up to J
    for i in range(1, J + 1):
        new = base[:]
        for t in range(i, J + 1):
            new[t] -= base[t - i]
        base = new
    if e >= 0:
        b = base
        times = e
    else:
        b = [0] * (J + 1); b[0] = 1
        for i in range(1, J + 1):
            for t in range(i, J + 1):
                b[t] += b[t - i]
        times = -e
    for _ in range(times):
        c = [sum(c[i] * b[t - i] for i in range(t + 1)) for t in range(J + 1)]
    return c

def check_cusp(row, h, k, z, J=25):
    ds = [d for d, _ in row]; es = [e for _, e in row]
    w = Fr(sum(es), 2); alpha = Fr(sum(d * e for d, e in row), 24)
    q = mp.exp(2j * mp.pi * (h + 1j * z) / k)
    lhs = mp.mpc(1)
    for d, e in row:
        lhs *= qpoch(q ** d) ** e
    psi = mp.mpc(1); Th = []; Delta = Fr(0)
    for d, e in row:
        g = gcd(d, k); hd = d * h // g; kd = k // g
        hdp = (-pow(hd, -1, kd)) % kd if kd > 1 else 0
        s = ded(hd, kd)
        psi *= mp.exp(-1j * mp.pi * e * mp.mpf(s.numerator) / s.denominator) * (mp.mpf(d)/g) ** (-mp.mpf(e) / 2)
        Th.append((Fr(hdp, kd), Fr(g * g, d)))
        Delta += -Fr(e * g * g, d)
    cs = [coeffs_power(e, J) for e in es]
    tot = mp.mpc(0)
    for js in itertools.product(range(J + 1), repeat=len(row)):
        cj = 1
        for ci, j in zip(cs, js):
            cj *= ci[j]
        if cj == 0:
            continue
        mu = Delta / 24 - sum(j * t[1] for j, t in zip(js, Th))
        theta = sum(j * t[0] for j, t in zip(js, Th))
        tot += cj * mp.exp(2j * mp.pi * (mp.mpf(theta.numerator)/theta.denominator)) * mp.exp(2 * mp.pi * (mp.mpf(mu.numerator)/mu.denominator) / (k * z))
    rhs = psi * z ** (-(mp.mpf(w.numerator)/w.denominator)) * mp.exp(2 * mp.pi * (mp.mpf(alpha.numerator)/alpha.denominator) * z / k) * tot
    return abs(lhs / rhs - 1)

rows = [((1, -1), (2, 4), (3, -3), (4, 1)), ((1, 3), (2, -2), (3, -3)), ((1, 4), (3, -2), (4, 2))]
for row in rows:
    for (h, k) in [(1, 2), (1, 3), (2, 5), (1, 4), (5, 6), (7, 12)]:
        z = mp.mpc(0.15, 0.08)
        print("cusp", row, h, k, mp.nstr(check_cusp(row, h, k, z, J=14), 5))
