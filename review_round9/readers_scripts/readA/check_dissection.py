# Independent numerical check of Theorem thm:dissection (paper sec 3): |a(n) - main| <= E_P + E_R,
# with E_P, E_R computed exactly as stated in the theorem (S, S', B, J_w), r = 1/4, s = 1 by default.
import mpmath as mp
from fractions import Fraction as Fr
from math import gcd, lcm
import itertools, sys

mp.mp.dps = 30

def M(x):
    x = Fr(x)
    return mp.mpf(x.numerator) / x.denominator

def ded(h, k):
    h %= k
    s = Fr(0)
    for r in range(1, k):
        a = Fr(r, k) - Fr(1, 2)
        x = Fr(h * r, k); fx = x - (x.numerator // x.denominator)
        b = 0 if fx == 0 else fx - Fr(1, 2)
        s += a * b
    return s

def series_pow(e, J):
    base = [0] * (J + 1); base[0] = 1
    for i in range(1, J + 1):
        new = base[:]
        for t in range(i, J + 1):
            new[t] -= base[t - i]
        base = new
    if e < 0:
        b = [0] * (J + 1); b[0] = 1
        for i in range(1, J + 1):
            for t in range(i, J + 1):
                b[t] += b[t - i]
        base = b
    c = [1] + [0] * J
    for _ in range(abs(e)):
        c = [sum(c[i] * base[t - i] for i in range(t + 1)) for t in range(J + 1)]
    return c

def coeffs(row, n):
    c = [1] + [0] * n
    for d, e in row:
        s = series_pow(e, n // d)
        sd = [0] * (n + 1)
        for j, v in enumerate(s):
            if j * d <= n:
                sd[j * d] = v
        c = [sum(c[i] * sd[t - i] for i in range(t + 1)) for t in range(n + 1)]
    return c

def terms_at(row, k, Jmax=60, principal=True, xi=None):
    """principal: list (mu, c, js); else return B(g) truncated direct sum."""
    gs = [gcd(d, k) for d, _ in row]
    wts = [Fr(g * g, d) for g, (d, _) in zip(gs, row)]
    Delta = -sum(Fr(e * g * g, d) for g, (d, e) in zip(gs, row))
    top = Delta / 24
    cs = [series_pow(e, Jmax) for _, e in row]
    out = []
    if principal:
        def rec(i, J, js, c):
            if i == len(row):
                if top - J > 0:
                    out.append((top - J, c, tuple(js)))
                return
            j = 0
            while J + j * wts[i] < top:
                rec(i + 1, J + j * wts[i], js + [j], c * cs[i][j]); j += 1
        rec(0, Fr(0), [], 1)
        return out, Delta
    # B direct: sum over mu_j <= 0 of |c_j| e^{2 pi xi mu_j}, truncated at j_d <= Jmax
    tot = mp.mpf(0)
    for js in itertools.product(range(Jmax + 1), repeat=len(row)):
        mu = top - sum(j * w for j, w in zip(js, wts))
        if mu > 0:
            continue
        c = 1
        for ci, j in zip(cs, js):
            c *= ci[j]
        if c:
            tot += abs(c) * mp.exp(2 * mp.pi * xi * M(mu))
    return tot

def check(row, n, r=Fr(1, 4), s=Fr(1)):
    w = Fr(sum(e for _, e in row), 2); nu = 1 - w
    alpha = Fr(sum(d * e for d, e in row), 24)
    L = lcm(*[d for d, _ in row])
    N = n + alpha
    Q = int(mp.floor(mp.sqrt(M(N) / M(s))))
    a = coeffs(row, n)[n]
    main = mp.mpf(0)
    for k in range(1, Q + 1):
        pts, Delta = terms_at(row, k)
        if not pts:
            continue
        hdat = []
        for h in range(k):
            if gcd(h, k) != 1:
                continue
            psi = mp.mpc(1); hp = []
            for d, e in row:
                g = gcd(d, k); hd = (d * h // g) % (k // g); kd = k // g
                hdp = (-pow(hd, -1, kd)) % kd if kd > 1 else 0
                sd = ded(hd, kd)
                psi *= mp.exp(-1j * mp.pi * e * M(sd)) * M(Fr(d, g)) ** (-M(e) / 2)
                hp.append(Fr(hdp, kd))
            hdat.append((h, psi, hp))
        for mu, c, js in pts:
            K = mp.mpc(0)
            for h, psi, hp in hdat:
                th = sum(j * x for j, x in zip(js, hp))
                K += mp.exp(-2j * mp.pi * n * h / k) * psi * c * mp.exp(2j * mp.pi * M(th))
            assert abs(K.imag) < 1e-15 * (1 + abs(K))
            y = 4 * mp.pi * mp.sqrt(M(mu) * M(N)) / k
            main += K.real * 2 * mp.pi / k * (M(mu) / M(N)) ** (M(nu) / 2) * mp.besseli(M(w - 1), y)
    E = a - main
    # bounds
    rr, ss = M(r), M(s)
    xi = rr * ss / (rr ** 2 + ss ** 2)
    Smax = mp.mpf(0); Bmax = mp.mpf(0)
    aa = -M(w)
    if w < 0:
        ca = max(mp.mpf(1), 2 ** (aa - 1))
        D0 = ca * (mp.gamma(aa + 1) * (2 * mp.pi * mp.sqrt(ss)) ** (-aa) + ss ** (aa / 2))
        Z = (rr ** 2 / ss + ss) ** (aa / 2)
    for g in [c for c in range(1, L + 1) if L % c == 0]:
        rho = mp.mpf(1)
        for d, e in row:
            rho *= M(Fr(d, gcd(d, g))) ** (-M(e) / 2)
        pts, _ = terms_at(row, g)
        if w >= 0:
            S = rho * sum(abs(c) * (1 + mp.exp(8 * mp.pi * M(mu) * rr / ss) * (mp.exp(2 * mp.pi * rr) - 1)) for mu, c, _ in pts)
        else:
            S = rho * sum(abs(c) * (D0 + Z * mp.exp(8 * mp.pi * M(mu) * rr / ss) * (mp.exp(2 * mp.pi * rr) - 1)) for mu, c, _ in pts)
        Smax = max(Smax, S)
        B = rho * terms_at(row, g, Jmax=40 if len(row) <= 2 else 18, principal=False, xi=xi)
        Bmax = max(Bmax, B)
    if w >= 0:
        EP = (2 * Q) ** M(w) / (mp.pi * M(N)) * Smax * Q * (Q + 1) / 2
    else:
        EP = M(N) ** (M(w) / 2) / (mp.pi * M(N)) * Smax * Q * (Q + 1) / 2
    Jsum = mp.mpf(0)
    for k in range(1, Q + 1):
        xk = k * rr / M(N)
        Jsum += mp.quad(lambda y: (xk ** 2 + y ** 2) ** (-M(w) / 2), [-1 / mp.mpf(Q + 1), 0, 1 / mp.mpf(Q + 1)])
    ER = mp.exp(2 * mp.pi * rr) * Bmax * Jsum
    print(row, "w=", w, "n=", n, "Q=", Q, "a=", a, "main=", mp.nstr(main, 12), "E=", mp.nstr(E, 6),
          "EP=", mp.nstr(EP, 4), "ER=", mp.nstr(ER, 4), "ratio=", mp.nstr(abs(E) / (EP + ER), 4))

rows = {
    "p(n)": ((1, -1),),
    "r11 w=-1": ((1, 3), (2, -2), (3, -3)),
    "r1 w=1/2": ((1, -1), (2, 4), (3, -3), (4, 1)),
    "r20 w=1": ((1, 2), (2, 2), (3, -2)),
    "r14 w=2": ((1, 4), (3, -2), (4, 2)),
    "r3 w=3/2": ((1, -1), (2, 5), (3, -3), (4, 2)),
    "r4 w=0": ((1, -1), (2, 3), (3, -3), (4, 1)),
    "r15 w=5/2": ((1, 4), (3, -2), (4, 3)),
    "theta w=1/2": ((1, 2), (2, -1)),
}
which = sys.argv[1:] or list(rows)
for name in which:
    for n in (30, 150, 400):
        check(rows[name], n)
