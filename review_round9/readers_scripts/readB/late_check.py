import sys
sys.argv = ["x", "16000"]
exec(open("indep_coeffs.py").read().split("def report")[0])
def sg(x): return '+' if x > 0 else '-' if x < 0 else '0'
for name, row, pat in (("2^1 3^1 4^-2 5^-2", {2: 1, 3: 1, 4: -2, 5: -2}, "+--++"),
                       ("2^2 3^-1 4^-2", {2: 2, 3: -1, 4: -2}, "++-"),
                       ("1^1 3^-1 4^-1 5^4", {1: 1, 3: -1, 4: -1, 5: 4}, "++-")):
    c = coeffs(row)
    s = [sg(x) for x in c]
    for lo, hi in ((2000, 5000), (3000, 6000)):
        found = None
        for q in range(1, 241):
            if all(s[n] == s[n - q] for n in range(lo + q, hi)):
                found = q; break
        exc = [n for n in range(lo, hi) if s[n] != pat[n % len(pat)]]
        print(name, (lo, hi), "least period on window:", found, "; exceptions to eventual pattern in window:", len(exc), exc[:6])
