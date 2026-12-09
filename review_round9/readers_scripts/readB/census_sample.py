import ctypes, ctypes.wintypes as wt, csv, random, time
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
gp = []; k = 1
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
B = {}
def base(d, e):
    key = (d, e > 0)
    if key not in B:
        if e > 0: B[key] = fmpz_poly(pent(N, d))
        else:
            c = [0] * (N + 1)
            for i in range(N // d + 1): c[i * d] = p[i]
            B[key] = fmpz_poly(c)
    return B[key]
def coeffs(row):
    r = fmpz_poly([1])
    for t in row.split():
        d, e = map(int, t.split('^'))
        for _ in range(abs(e)): r = r.mul_low(base(d, e), N + 1)
    return [int(r[i]) for i in range(N + 1)]
C = list(csv.DictReader(open(r"C:\Data\math_handoff\etaquotients\data\census_S8.csv")))
random.seed(12345)
pp = [r for r in C if r['status'] == 'purely periodic' and int(r['exact_to']) <= N]
ev = [r for r in C if r['status'] == 'eventually periodic' and int(r['exact_to']) <= N]
part = [r for r in C if r['status'] == 'partial']
sample = random.sample(pp, 40) + random.sample(ev, 40)
bad = 0
for r in sample:
    pat = r['pattern']; P = len(pat)
    c = coeffs(r['row'])
    M = int(r['exact_to'])
    v = [n for n in range(M + 1) if pat[n % P] in '+-0' and ('+' if c[n] > 0 else '-' if c[n] < 0 else '0') != pat[n % P]]
    # beyond exact_to up to N (consistency with proved eventual pattern)
    vbeyond = [n for n in range(M + 1, N + 1) if ('+' if c[n] > 0 else '-' if c[n] < 0 else '0') != pat[n % P] and n >= int(r['n1'])]
    fv = v[0] if v else ''
    lv = v[-1] if v else ''
    ok = (str(fv) == r['first_violation'] and str(lv) == r['last_violation'] and not vbeyond)
    if not ok:
        bad += 1
        print("MISMATCH", r['row'], r['status'], pat, r['first_violation'], r['last_violation'], fv, lv, vbeyond[:5])
print("sampled", len(sample), "mismatches", bad)
# partial: check the +,-,0 classes up to 2000 consistent with recorded last violation
pbad = 0
for r in random.sample([x for x in part if x["exact_to"] and int(x["exact_to"]) <= N], 20):
    pat = r['pattern']; P = len(pat)
    c = coeffs(r['row'])
    M = int(r['exact_to'])
    v = [n for n in range(M + 1) if pat[n % P] in '+-0' and ('+' if c[n] > 0 else '-' if c[n] < 0 else '0') != pat[n % P]]
    if str(v[-1] if v else '') != r['last_violation']:
        pbad += 1; print("partial mismatch", r['row'], pat, r['last_violation'], v[-3:])
print("partial sampled 20, mismatches", pbad)
