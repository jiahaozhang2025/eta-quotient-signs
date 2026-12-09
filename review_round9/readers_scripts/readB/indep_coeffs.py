import ctypes, ctypes.wintypes as wt, sys, time
k32 = ctypes.WinDLL("kernel32")
k32.GetCurrentProcess.restype = wt.HANDLE
k32.GetCurrentProcess.argtypes = []
k32.SetPriorityClass.restype = wt.BOOL
k32.SetPriorityClass.argtypes = [wt.HANDLE, wt.DWORD]
k32.SetPriorityClass(k32.GetCurrentProcess(), 0x40)  # IDLE_PRIORITY_CLASS

from flint import fmpz_poly

N = int(sys.argv[1]) if len(sys.argv) > 1 else 16000

def pent(N, d=1):
    c = [0] * (N + 1)
    c[0] = 1
    k = 1
    while True:
        a = d * k * (3 * k - 1) // 2
        if a > N: break
        s = -1 if k % 2 else 1
        c[a] += s
        b = d * k * (3 * k + 1) // 2
        if b <= N: c[b] += s
        k += 1
    return c

# partition numbers by Euler recurrence (independent of flint series inversion)
t0 = time.time()
p = [0] * (N + 1)
p[0] = 1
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
print("partitions done", round(time.time() - t0, 1), "s; p(100) =", p[100])

def base(d, e):
    if e > 0:
        return fmpz_poly(pent(N, d))
    c = [0] * (N + 1)
    for i in range(N // d + 1):
        c[i * d] = p[i]
    return fmpz_poly(c)

def coeffs(row):
    r = fmpz_poly([1])
    for d, e in row.items():
        b = base(d, e)
        for _ in range(abs(e)):
            r = r.mul_low(b, N + 1)
    return [int(r[i]) for i in range(N + 1)]

def sgnc(x):
    return '+' if x > 0 else '-' if x < 0 else '0'

def report(name, row, pat, upto=None):
    c = coeffs(row)
    M = N if upto is None else upto
    v = [n for n in range(M + 1) if sgnc(c[n]) != pat[n % len(pat)]]
    print(f"{name:28s} pattern {pat}: n<={M}: {len(v)} exceptions; last {v[-1] if v else None}; first few {v[:8]}")
    return c, v

c, v = report("2^1 3^1 4^-2 5^-2", {2: 1, 3: 1, 4: -2, 5: -2}, "+--++")
# what does the sequence look like up to a few thousand?
for lo, hi in ((0, 2000), (2000, 5000), (5000, 10000), (10000, 15060)):
    print(f"   exceptions in [{lo},{hi}): {sum(1 for n in v if lo <= n < hi)}")
# period-5 pattern on [1000,5000] by majority
for lo, hi in ((1000, 5000), (5000, 15000)):
    maj = ''
    for r in range(5):
        cnt = {'+': 0, '-': 0, '0': 0}
        for n in range(lo + ((r - lo) % 5), hi, 5):
            cnt[sgnc(c[n])] += 1
        maj += max(cnt, key=cnt.get) + str(cnt)
    print("   majority signs by class mod 5 on", (lo, hi), maj)
# exceptions by class
from collections import Counter
print("   exceptions by n mod 5:", Counter(n % 5 for n in v), "; by n mod 10:", sorted(Counter(n % 10 for n in v).items()))
print("   last 10 exceptions:", v[-10:])
report("2^2 3^-1 4^-2", {2: 2, 3: -1, 4: -2}, "++-")
report("1^1 3^-1 4^-1 5^4", {1: 1, 3: -1, 4: -1, 5: 4}, "++-")
report("1^1 2^-2", {1: 1, 2: -2}, "+-", 5000)
report("1^5 5^-3", {1: 5, 5: -3}, "+-++---++-0-++-+-++-0-++-", 8000)
report("1^1 5^-2", {1: 1, 5: -2}, "+--00", 5000)
report("1^-1 2^2 3^-1", {1: -1, 2: 2, 3: -1}, "++0", 5000)
report("1^1 2^-1 4^1 5^-2", {1: 1, 2: -1, 4: 1, 5: -2}, "+-0-0", 5000)
report("1^1 2^1 3^-3 4^3", {1: 1, 2: 1, 3: -3, 4: 3}, "+--+--+--+--+--+-0", 5000)
print("total", round(time.time() - t0, 1), "s")
