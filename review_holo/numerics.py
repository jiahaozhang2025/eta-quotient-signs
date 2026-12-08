"""Independent numerical checks (reviewer) of the modularity inputs of holo_identity.py, using only the eta
product, q-series and mpmath (no Dedekind sums, no project code):
 1. DS Eisenstein series E_2^{A,B}(t tau) (with DS constant delta(A) L(-1,B)) satisfy
    E(t gamma tau) = chi_12(d) (c tau + d)^2 E(t tau) for gamma in Gamma0(12 t); a control with a wrong constant fails.
 2. G = eta^5(t) eta^2(2t) / eta^3(3t): G(gamma tau) = chi_12(d) (c tau+d)^2 G(tau) on Gamma0(24).
 3. On Gamma' = Gamma0(864) cap Gamma1(6): G_r and E'_r both pick up chi_12(d)(c tau+d)^2, and G_r - E'_r ~ 0.
 4. Row 3 (g = G(4 tau)): Theta/g, Theta9/g invariant on Gamma0(576) cap Gamma1(24) (and the multiplier of
    Theta/g on the rest of Gamma0(576)); g_R/g and Theta_R/Theta invariant on Gamma'; D(tau) ~ 0.
"""
import random
from math import gcd

import mpmath as mp

mp.mp.dps = 50
TOL = mp.mpf(10) ** -30
random.seed(12345)


def kron(a, n):
    if n < 0:
        return kron(a, -n) * (-1 if a < 0 else 1)
    if n == 0:
        return 1 if abs(a) == 1 else 0
    res = 1
    while n % 2 == 0:
        n //= 2
        if a % 2 == 0:
            return 0
        res *= 1 if a % 8 in (1, 7) else -1
    a %= n
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                res = -res
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            res = -res
        a %= n
    return res if n == 1 else 0


CH = {1: lambda n: 1, 12: lambda n: kron(12, n), -4: lambda n: kron(-4, n), -3: lambda n: kron(-3, n)}
COND = {1: 1, 12: 12, -4: 4, -3: 3}


def eta(tau):
    q = mp.exp(2j * mp.pi * tau)
    p = mp.mpc(1)
    qn = q
    eps = mp.mpf(10) ** (-mp.mp.dps - 5)
    while abs(qn) > eps:
        p *= 1 - qn
        qn *= q
    return mp.exp(1j * mp.pi * tau / 12) * p


def eta_quot(row, tau):
    v = mp.mpc(1)
    for dl, e in row:
        v *= eta(dl * tau) ** e
    return v


def qseries(coef, tau):
    q = mp.exp(2j * mp.pi * tau)
    s = mp.mpc(0)
    qn = mp.mpc(1)
    for c in coef:
        if c:
            s += c * qn
        qn *= q
    return s


def nterms(im, growth=3):
    return int(int((mp.mp.dps + 8) * mp.log(10) / (2 * mp.pi * im)) * 1.25) + 100


_DIV = [[]]


def divs(m):
    if m >= len(_DIV):
        N = max(2 * m, 1000)
        tab = [[] for _ in range(N + 1)]
        for d in range(1, N + 1):
            for k in range(d, N + 1, d):
                tab[k].append(d)
        _DIV[:] = tab
    return _DIV[m]


def sigma_AB(A, B, m):
    return sum(CH[A](m // d) * CH[B](d) * d for d in divs(m))


def bern2_char(B):
    f = COND[B]
    return f * sum(CH[B](a) * (mp.mpf(a) ** 2 / f ** 2 - mp.mpf(a) / f + mp.mpf(1) / 6) for a in range(1, f + 1))


def eis_coef(A, B, t, N, const_override=None):
    const = (-bern2_char(B) / 2 if A == 1 else 0) if const_override is None else const_override
    c = [mp.mpf(0)] * (N + 1)
    c[0] = const
    for n in range(t, N + 1, t):
        c[n] = 2 * sigma_AB(A, B, n // t)
    return c


def rand_gamma(Mc, Qd=1, cs=(1, -1, 2), dmod=None):
    """random (a,b,c,d) with Mc | c and d = 1 mod Qd (or d = dmod mod 24 if given)."""
    while True:
        c = Mc * random.choice(cs)
        d = random.randint(-3 * abs(c), 3 * abs(c))
        if gcd(c, d) != 1:
            continue
        if dmod is not None:
            if d % dmod[1] != dmod[0]:
                continue
        elif (d - 1) % Qd:
            continue
        a = pow(d, -1, abs(c))
        b = (a * d - 1) // c
        assert a * d - b * c == 1
        return (a, b, c, d)


def mob(g, tau):
    a, b, c, d = g
    return (a * tau + b) / (c * tau + d)


def relerr(x, y):
    return abs(x - y) / max(abs(x), abs(y), mp.mpf(10) ** -200)


def test_eisenstein():
    print("1. Eisenstein series E_2^{A,B}(t tau): transformation chi_12(d)(c tau+d)^2 on Gamma0(12 t)")
    worst = mp.mpf(0)
    for A, B in ((1, 12), (12, 1), (-3, -4), (-4, -3)):
        for t in (1, 2, 3, 6):
            for _ in range(3):
                g = rand_gamma(12 * t)
                a, b, c, d = g
                y = mp.mpf(random.choice((0.6, 0.8, 1.3)))
                tau = mp.mpf(-d) / c + 1j * y / abs(c) + mp.mpf(random.random()) / (5 * abs(c))
                im_min = min(mp.im(t * tau), mp.im(t * mob(g, tau)))
                N = nterms(im_min)
                co = eis_coef(A, B, t, N * t)
                lhs = qseries(co, mob(g, tau))
                rhs = CH[12](d) * (c * tau + d) ** 2 * qseries(co, tau)
                worst = max(worst, relerr(lhs, rhs))
    print(f"   worst relative error over 48 tests: {mp.nstr(worst, 3)}  -> {'OK' if worst < TOL else 'FAIL'}")
    # control: E^{1,chi12} without its constant term must fail; with trivial character must fail
    g = rand_gamma(12)
    a, b, c, d = g
    while CH[12](d) != -1:
        g = rand_gamma(12)
        a, b, c, d = g
    tau = mp.mpf(-d) / c + 1j * mp.mpf(0.8) / abs(c)
    N = nterms(min(mp.im(tau), mp.im(mob(g, tau))))
    co = eis_coef(1, 12, 1, N, const_override=0)
    e1 = relerr(qseries(co, mob(g, tau)), CH[12](d) * (c * tau + d) ** 2 * qseries(co, tau))
    co = eis_coef(12, 1, 1, N)
    e2 = relerr(qseries(co, mob(g, tau)), (c * tau + d) ** 2 * qseries(co, tau))
    print(f"   controls (must be large): no constant in E^(1,chi12): {mp.nstr(e1, 3)}; trivial character: {mp.nstr(e2, 3)}")
    print(f"   L(-1, chi_12) = -B_2,chi/2 = {mp.nstr(-bern2_char(12) / 2, 10)}")


ROW2 = ((1, 5), (2, 2), (3, -3))


def test_G_multiplier():
    print("2. G = eta^5 eta(2t)^2 / eta(3t)^3: G(gamma tau) = chi_12(d)(c tau+d)^2 G(tau) on Gamma0(24)")
    worst = mp.mpf(0)
    vals = []
    for _ in range(12):
        g = rand_gamma(24, cs=(1, -1, 2, 3))
        a, b, c, d = g
        tau = mp.mpf(-d) / c + 1j * mp.mpf(random.choice((0.7, 1.0, 1.4))) / abs(c)
        ratio = eta_quot(ROW2, mob(g, tau)) / ((c * tau + d) ** 2 * eta_quot(ROW2, tau))
        worst = max(worst, abs(ratio - CH[12](d)))
        vals.append(CH[12](d))
    print(f"   worst |v - chi_12(d)| over 12 tests (chi values {sorted(set(vals))}): {mp.nstr(worst, 3)} "
          f"-> {'OK' if worst < TOL else 'FAIL'}")


EIS2 = {
    2: [(mp.mpf(-1) / 2, (1, 12, 2)), (mp.mpf(1) / 2, (1, 12, 6)), (2, (12, 1, 2)), (-6, (12, 1, 6)),
        (mp.mpf(-1) / 2, (-3, -4, 2)), (mp.mpf(-3) / 2, (-3, -4, 6)), (2, (-4, -3, 2)), (2, (-4, -3, 6))],
    5: [(mp.mpf(1) / 2, (1, 12, 1)), (mp.mpf(-1) / 2, (1, 12, 2)), (mp.mpf(-1) / 2, (1, 12, 3)), (mp.mpf(1) / 2, (1, 12, 6)),
        (-1, (12, 1, 1)), (2, (12, 1, 2)), (3, (12, 1, 3)), (-6, (12, 1, 6)),
        (mp.mpf(-1) / 2, (-3, -4, 1)), (mp.mpf(-1) / 2, (-3, -4, 2)), (mp.mpf(-3) / 2, (-3, -4, 3)), (mp.mpf(-3) / 2, (-3, -4, 6)),
        (1, (-4, -3, 1)), (2, (-4, -3, 2)), (1, (-4, -3, 3)), (2, (-4, -3, 6))],
}


def Eprime_coef(r, N):
    c = [mp.mpf(0)] * (N + 1)
    for x, (A, B, t) in EIS2[r]:
        co = eis_coef(A, B, t, N)
        for n in range(N + 1):
            if co[n]:
                c[n] += x * co[n] / 2  # E = const + 2 sum sigma q^n ; E' = sum x_i E_i / 2
    return c


def restricted(f, tau, P, R):
    s = mp.mpc(0)
    for j in range(P):
        s += mp.exp(-2j * mp.pi * j * R / P) * f(tau + mp.mpf(j) / P)
    return s / P


def test_row2_on_gammaprime():
    print("3. Row 1^5 2^2 3^-3 on Gamma0(864) cap Gamma1(6): G_r, E'_r both with chi_12(d); D = G_r - E'_r ~ 0")
    G = lambda z: eta_quot(ROW2, z)
    for r in (2, 5):
        g = rand_gamma(864, Qd=6, cs=(1, -1))
        a, b, c, d = g
        tau = mp.mpf(-d) / c + 1j * mp.mpf(1) / abs(c) + mp.mpf(1) / (7 * abs(c))
        gt = mob(g, tau)
        aut = CH[12](d) * (c * tau + d) ** 2
        Gr_t, Gr_gt = restricted(G, tau, 6, r), restricted(G, gt, 6, r)
        N = nterms(min(mp.im(tau), mp.im(gt)))
        Ec = Eprime_coef(r, N)
        E_t, E_gt = qseries(Ec, tau), qseries(Ec, gt)
        print(f"   r={r}, gamma=({a},{b};{c},{d}), chi_12(d)={CH[12](d)}: |G_r|={mp.nstr(abs(Gr_t), 5)}; "
              f"G_r rel.err {mp.nstr(relerr(Gr_gt, aut * Gr_t), 3)}; E'_r rel.err {mp.nstr(relerr(E_gt, aut * E_t), 3)}; "
              f"|G_r - E'_r|/|G_r| at tau {mp.nstr(relerr(Gr_t, E_t), 3)}, at gamma tau {mp.nstr(relerr(Gr_gt, E_gt), 3)}", flush=True)


ROW3 = ((4, 2), (8, 1), (12, -2), (16, 2))
TH = ((1, -6), (2, 15), (4, -6))
TH9 = ((9, -6), (18, 15), (36, -6))


def test_row3():
    print("4. Row 1^2 2^1 3^-2 4^2, g = G(4 tau), Gamma' = Gamma0(576) cap Gamma1(24)")
    g_ = lambda z: eta_quot(ROW3, z)
    th = lambda z: eta_quot(TH, z)
    th9 = lambda z: eta_quot(TH9, z)
    worst = mp.mpf(0)
    for _ in range(4):
        gm = rand_gamma(576, Qd=24, cs=(1, -1))
        a, b, c, d = gm
        tau = mp.mpf(-d) / c + 1j * mp.mpf(1) / abs(c) + mp.mpf(1) / (5 * abs(c))
        gt = mob(gm, tau)
        for X in (th, th9):
            v = (X(gt) / g_(gt)) / (X(tau) / g_(tau))
            worst = max(worst, abs(v - 1))
    print(f"   Theta/g, Theta9/g invariant on 4 random elements of Gamma': worst |v-1| = {mp.nstr(worst, 3)} "
          f"-> {'OK' if worst < TOL else 'FAIL'}")
    # multiplier of Theta/g on Gamma0(576) by d mod 24 (control: must be nontrivial somewhere)
    out = {}
    for dm in (1, 5, 7, 11, 13, 17, 19, 23):
        gm = rand_gamma(576, cs=(1,), dmod=(dm, 24))
        a, b, c, d = gm
        tau = mp.mpf(-d) / c + 1j * mp.mpf(1) / abs(c)
        gt = mob(gm, tau)
        v = (th(gt) / g_(gt)) / (th(tau) / g_(tau))
        out[dm] = mp.nstr(v, 6)
    print(f"   multiplier of Theta/g on Gamma0(576) by d mod 24: {out}")
    # translates: g_R / g and Theta_R / Theta invariant on Gamma' (R = 9, 21); D ~ 0
    for R, s in ((9, 1), (21, -1)):
        gm = rand_gamma(576, Qd=24, cs=(1, -1))
        a, b, c, d = gm
        tau = mp.mpf(-d) / c + 1j * mp.mpf(1) / abs(c) + mp.mpf(1) / (3 * abs(c))
        gt = mob(gm, tau)
        gR = (restricted(g_, tau, 24, R), restricted(g_, gt, 24, R))
        tR = (restricted(th, tau, 24, R), restricted(th, gt, 24, R))
        t9R = (restricted(th9, tau, 24, R), restricted(th9, gt, 24, R))
        e1 = relerr(gR[1] / g_(gt), gR[0] / g_(tau))
        e2 = relerr(tR[1] / g_(gt), tR[0] / g_(tau))
        e3 = relerr(t9R[1] / g_(gt), t9R[0] / g_(tau))
        Dv = [gR[i] + s * (tR[i] / 24 + t9R[i] / 8) for i in (0, 1)]
        print(f"   R={R}, gamma=({a},{b};{c},{d}): g_R/g inv. {mp.nstr(e1, 3)}; Theta_R/g inv. {mp.nstr(e2, 3)}; "
              f"Theta9_R/g inv. {mp.nstr(e3, 3)}; |D|/|g_R| = {mp.nstr(abs(Dv[0]) / abs(gR[0]), 3)}, "
              f"{mp.nstr(abs(Dv[1]) / abs(gR[1]), 3)}", flush=True)


if __name__ == "__main__":
    import sys
    which = sys.argv[1:] or ["1", "2", "3", "4"]
    if "1" in which:
        test_eisenstein()
    if "2" in which:
        test_G_multiplier()
    if "3" in which:
        test_row2_on_gammaprime()
    if "4" in which:
        test_row3()
