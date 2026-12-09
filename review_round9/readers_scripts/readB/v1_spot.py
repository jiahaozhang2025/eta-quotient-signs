import sys
sys.argv = ["x", "6000"]
exec(open("indep_coeffs.py").read().split("def report")[0])
def sg(x): return '+' if x > 0 else '-' if x < 0 else '0'
cases = [("1^7 2^-3 3^-4 4^-3 5^1", {1: 7, 2: -3, 3: -4, 4: -3, 5: 1}, "+-+--++-++--", "+-+", 1693),
         ("1^3 2^-7 3^-10 4^1 5^1", {1: 3, 2: -7, 3: -10, 4: 1, 5: 1}, "+-+-++", "+", 4075),
         ("1^4 2^-4 3^-3 4^-1 5^-10", {1: 4, 2: -4, 3: -3, 4: -1, 5: -10}, "+-+-+--++-", "+-", 3126),
         ("1^9 2^-7 3^-5 4^2 5^-9", {1: 9, 2: -7, 3: -5, 4: 2, 5: -9}, "+-+-+-++--", "+-+---++--", 5810),
         ("1^2 2^3 3^-6 4^-9 5^-4", {1: 2, 2: 3, 3: -6, 4: -9, 5: -4}, "+--++-++--+-", "++-", 2353)]
for name, row, listed, ev, n1 in cases:
    c = coeffs(row)
    s = [sg(x) for x in c]
    M = min(N, max(n1, 2000))
    fv = next((n for n in range(N + 1) if s[n] != listed[n % len(listed)]), None)
    lv = max((n for n in range(M + 1) if s[n] != ev[n % len(ev)]), default=None)
    print(name, "first violation of listed:", fv, "| last exception of eventual up to", M, ":", lv)
