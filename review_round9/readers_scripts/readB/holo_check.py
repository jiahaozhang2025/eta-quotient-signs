import ctypes, ctypes.wintypes as wt, sys, time, math
from fractions import Fraction as Fr
k32 = ctypes.WinDLL("kernel32")
k32.GetCurrentProcess.restype = wt.HANDLE
k32.GetCurrentProcess.argtypes = []
k32.SetPriorityClass.restype = wt.BOOL
k32.SetPriorityClass.argtypes = [wt.HANDLE, wt.DWORD]
k32.SetPriorityClass(k32.GetCurrentProcess(), 0x40)
from flint import fmpz_poly

N = 6000
def pent(N, d=1):
    c = [0] * (N + 1); c[0] = 1; k = 1
    while True:
        a = d * k * (3 * k - 1) // 2
        if a > N: break
        s = -1 if k % 2 else 1
        c[a] += s
        b = d * k * (3 * k + 1) // 2
        if b <= N: c[b] += s
        k += 1
    return c
p = [0] * (N + 1); p[0] = 1
gp = []
k = 1
while True:
    a = k * (3 * k - 1) // 2
    if a > N: break
    gp.append((a, 1 if k % 2 else -1))
    b = k * (3 * k + 1) // 2
    if b <= N: gp.append((b, 1 if k % 2 else -1))
    k += 1
gp.sort()
for n in range(1, N + 1):
    s = 0
    for g, sg in gp:
        if g > n: break
        s += sg * p[n - g]
    p[n] = s
def coeffs(row):
    r = fmpz_poly([1])
    for d, e in row.items():
        if e > 0: b = fmpz_poly(pent(N, d))
        else:
            c = [0] * (N + 1)
            for i in range(N // d + 1): c[i * d] = p[i]
            b = fmpz_poly(c)
        for _ in range(abs(e)): r = r.mul_low(b, N + 1)
    return [int(r[i]) for i in range(N + 1)]

def chi(D, n):
    if D == -4: return (0, 1, 0, -1)[n % 4]
    if D == -3: return (0, 1, -1)[n % 3]
    if D == 12: return {1: 1, 11: 1, 5: -1, 7: -1}.get(n % 12, 0)
    if D == 8: return {1: 1, 7: 1, 3: -1, 5: -1}.get(n % 8, 0)
def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0] if n < 50 else sorted(set(x for d in range(1, math.isqrt(n) + 1) if n % d == 0 for x in (d, n // d)))

# (a) 1^5 2^2 3^-3
a = coeffs({1: 5, 2: 2, 3: -3})
def T(m): return sum(Fr(chi(12, e), e) for e in divisors(m))
bad = 0; cnt = 0
for n in range(1, N + 1):
    if n % 6 == 5:
        want = -(2 + chi(-4, n)) * n * T(n)
    elif n % 6 == 2:
        m = n // 2; j = 0
        while m % 2 == 0: m //= 2; j += 1
        assert n == 2 ** (j + 1) * m
        want = (2 ** (j + 2) - chi(12, m)) * m * T(m)
    else: continue
    cnt += 1
    bad += (want != a[n])
print("Thm formulas (a): checked", cnt, "values, mismatches", bad)
# sign pattern +-++-- for all n<=N
pat = "+-++--"
print("  pattern +-++-- violations n<=N:", sum(1 for n in range(N + 1) if ((a[n] > 0) - (a[n] < 0)) != {'+': 1, '-': -1}[pat[n % 6]]))

# (b) 1^2 2^1 3^-2 4^2
a = coeffs({1: 2, 2: 1, 3: -2, 4: 2})
M = 4 * N + 1
r3 = [0] * (M + 1)
sq = [i * i for i in range(math.isqrt(M) + 1)]
th = [0] * (M + 1)
for i in range(len(sq)): th[sq[i]] += 1 if i == 0 else 2
tp = fmpz_poly(th)
t3 = (tp * tp).mul_low(tp, M + 1)
r3 = [int(t3[i]) for i in range(M + 1)]
bad = 0; cnt = 0
for n in range(2, N + 1, 3):
    D = 4 * n + 1
    want = -chi(8, D) * (Fr(r3[D], 24) + (Fr(r3[D // 9], 8) if D % 9 == 0 else 0))
    cnt += 1; bad += (want != a[n])
print("Thm formulas (b): checked", cnt, "values, mismatches", bad)
pat = "+--+-+"
print("  pattern +--+-+ violations n<=N:", sum(1 for n in range(N + 1) if ((a[n] > 0) - (a[n] < 0)) != {'+': 1, '-': -1}[pat[n % 6]]))

# row 1^4 2^4 3^-2: check |b(D) - D'^2 T2(D') W| <= d(D') D' U(nu)
a = coeffs({1: 4, 2: 4, 3: -2})
worst = 0; viol = 0
for n in range(N + 1):
    D = 4 * n + 1
    nu = 0; Dp = D
    while Dp % 3 == 0: Dp //= 3; nu += 1
    ds = divisors(Dp)
    T2 = sum(Fr(chi(-4, e), e * e) for e in ds)
    if nu == 0:
        W = Fr(1, 56) * 2 + Fr(3, 56) * (chi(12, D) + chi(-3, D))
        assert W == (Fr(1, 7) if D % 12 == 1 else Fr(-1, 14))
        U = Fr(69, 56)
        Ub = float(U)
    else:
        W = -Fr(1, 5) * ((-1) ** nu + Fr(27, 7) * 9 ** (nu - 1))
        Ub = 12 / 7 * 3 ** (nu / 2)
    main = Dp * Dp * T2 * W
    err = abs(a[n] - main)
    bound = len(ds) * Dp * Ub
    r = float(err) / bound if bound else 0
    worst = max(worst, r)
    if float(err) > bound * (1 + 1e-12): viol += 1
    s = (a[n] > 0) - (a[n] < 0)
    if s != {0: 1, 1: -1, 2: -1}[n % 3]: print("sign violation", n)
print("row144: max |b-main|/(d D' U) =", round(worst, 6), " bound violations:", viol)
# GHN / Ligozat for g = eta(4t)^4 eta(8t)^4 eta(12t)^-2 at level 144
row = {4: 4, 8: 4, 12: -2}
print("GHN:", sum(d * e for d, e in row.items()), sum((144 // d) * e for d, e in row.items()))
mins = min(sum(Fr(math.gcd(c, d) ** 2 * e, d) for d, e in row.items()) for c in divisors(144))
print("Ligozat min over c|144 of sum gcd(c,d)^2 e/d:", mins)
# Index / Sturm numbers
def idx0(N):
    r = Fr(N)
    for q in (2, 3, 5, 7):
        if N % q == 0: r *= Fr(q + 1, q)
    return r
print("[SL2:G0(144)]", idx0(144), "[SL2:G0(864)]", idx0(864), "[SL2:G0(576)]", idx0(576), "[SL2:G0(864)cap G1(6)]", idx0(864) * 2, "[G0(576)cap G1(24)]", idx0(576) * 8)
print("primes 5..431:", sum(1 for q in range(5, 432) if all(q % r for r in range(2, int(q ** 0.5) + 1))))
print("9/pi^2 =", 9 / math.pi ** 2, " 2/5^(1/3)=", 2 / 5 ** (1 / 3), " 2/7^(1/3)=", 2 / 7 ** (1 / 3), "prod", 2 / 5 ** (1 / 3) * 2 / 7 ** (1 / 3))
# thresholds of Prop row144
c = 0.9118
for nm, W, U, mult in (("nu0,1mod12", 1 / 7, 69 / 56, 1), ("nu0,5mod12", 1 / 14, 69 / 56, 1),
                        ("nu1", 4 / 7, 4 * 3 ** 0.5 / 7 * 3, 3), ("nu2", 50 / 7, 4 * 3 ** 0.5 / 7 * 9, 9)):
    rho = U / (c * W)
    print(nm, "D >", mult * (1.23 * rho) ** 1.5)
nu = 3
print("rho_3 bound", 4 * 3 ** 0.5 / 7 * 27 * 5 / (c * (27 / 7 * 81 - 1)))
print("rates", math.sqrt(31 / 180) / 4, math.sqrt(23 / 240) / 3, 4 * math.pi * (math.sqrt(23 / 240) / 3 - math.sqrt(31 / 180) / 4))
