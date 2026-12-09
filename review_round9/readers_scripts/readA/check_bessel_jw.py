import mpmath as mp
mp.mp.dps = 25
f = lambda y: mp.exp(y) / mp.sqrt(2 * mp.pi * y)

def ell_nu(nu, x0):
    return (1 - 1 / (2 * mp.sqrt(x0))) ** (nu - 0.5) * mp.gammainc(nu + 0.5, 0, mp.sqrt(x0), regularized=True)

def pm(m, y):
    return sum(mp.factorial(m + j) / (mp.factorial(j) * mp.factorial(m - j)) * (2 * y) ** (-j) for j in range(m + 1))

worst = {}
for w2 in range(-9, 8):  # w = w2/2
    w = mp.mpf(w2) / 2
    for y in [mp.mpf(v) for v in (0.05, 0.3, 1, 1.5, 3, 7, 15, 40, 120)]:
        I = mp.besseli(w - 1, y)
        # upper bound table
        if w >= 1.5:
            C, ymin = 1, 0
        elif w == 1:
            C, ymin = mp.pi / 2, 0
        elif w == 0.5:
            C, ymin = 2, 0
        elif w2 % 2 == 0:
            C, ymin = 1, 0
        else:
            m = int(mp.mpf(0.5) - w)
            ys = mp.mpf(0.3)
            C, ymin = 1 + 2 * mp.exp(-2 * ys) * pm(m, ys), ys
        if y >= ymin:
            r = abs(I) / (C * f(y))
            worst[('U', float(w))] = max(worst.get(('U', float(w)), 0), r)
        # lower bound: for x >= x0 >= 1 take x0 = x
        if y >= 1:
            x0 = y
            if w >= 1.5:
                l = ell_nu(w - 1, x0)
            elif w == 1:
                l = mp.erf(mp.pi * mp.sqrt(x0 / 2))
            elif w == 0.5:
                l = 1
            elif w2 % 2 == 0:
                l = ell_nu(1 - w, x0)
            else:
                m = int(mp.mpf(0.5) - w)
                l = ell_nu(1 - w, x0) - 2 * mp.exp(-2 * x0) * pm(m, x0)
            r = (f(y) * l) / I if I > 0 else mp.inf
            worst[('L', float(w))] = max(worst.get(('L', float(w)), 0), r)
for k, v in sorted(worst.items()):
    print(k, mp.nstr(v, 6))

# Lemma JW: tau_w = X^{1-w} sum_{k<=Q} J_w(k) vs table
def tau(w, N, r, s):
    X = mp.sqrt(N); Q = int(mp.floor(mp.sqrt(N / s)))
    tot = 0
    for k in range(1, Q + 1):
        xk = k * r / N
        tot += mp.quad(lambda y: (xk ** 2 + y ** 2) ** (-w / 2), [-1 / mp.mpf(Q + 1), 0, 1 / mp.mpf(Q + 1)])
    return X ** (1 - w) * tot

def bound(w, N, r, s):
    X = mp.sqrt(N)
    if w < 0:
        a = -w; Z = (r * r / s + s) ** (a / 2); return 2 * Z * X
    if w == 0: return 2 * X
    if w < 1: return 2 / (1 - w) * (s ** (-w / 2) * X + X ** (1 - w))
    if w == 1: return 4 * s ** -0.5 * (2 * mp.sqrt(s) / r) ** 0.5 * X ** 1.5
    cw = mp.sqrt(mp.pi) * mp.gamma((w - 1) / 2) / mp.gamma(w / 2)
    if w < 2: return cw * r ** (1 - w) * s ** (-(2 - w) / 2) * X / (2 - w)
    if w == 2: return mp.pi / r * (X + 2 * s ** -0.25 * X ** 1.5)
    return cw * r ** (1 - w) * (1 + 1 / (w - 2)) * X ** (w - 1)

mx = 0
for w in [-3, -1.5, -0.5, 0, 0.5, 1, 1.5, 2, 2.5, 4]:
    for (r, s) in [(0.25, 1), (0.5, 0.5), (0.5, 4), (0.125, 0.5)]:
        for N in [4.3, 37.7, 400.1, 2500.9]:
            if N < s: continue
            t = tau(mp.mpf(w), mp.mpf(N), mp.mpf(r), mp.mpf(s)); b = bound(mp.mpf(w), mp.mpf(N), mp.mpf(r), mp.mpf(s))
            mx = max(mx, t / b)
            if t > b: print("JW VIOLATION", w, r, s, N, t, b)
print("max tau/bound", mp.nstr(mx, 5))
