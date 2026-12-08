"""Reviewer (row 144): re-derive the constants of the threshold step without the proof script.

 - W(b): Eisenstein main-term factor from the y-values, by exact rational arithmetic, vs the closed form for b <= 200.
 - prod_{p >= 5} (1 - p^-2) = 9/pi^2 (exact), vs the script's lower bound 0.91189.
 - max d(N') / N'^(1/3) over N' <= 2*10^6, gcd(N', 6) = 1, and the theoretical sup prod_p max_e (e+1)/p^(e/3).
 - thresholds N0(b) with the stated constants (S0 = 1.2321429, K = 0.98974 per 3^b).
Usage: python -P review_row144/thresholds.py
"""
from fractions import Fraction as Fr
from math import pi

Y = {(1, -4): {1: Fr(1, 56), 3: Fr(3, 7), 9: Fr(-81, 56)}, (-4, 1): {1: Fr(1, 56), 3: Fr(-3, 7), 9: Fr(-81, 56)},
     (-3, 12): {1: Fr(3, 56)}, (12, -3): {1: Fr(3, 56)}}
CH = {1: lambda n: 1, -4: lambda n: (0, 1, 0, -1)[n % 4], -3: lambda n: (0, 1, -1)[n % 3],
      12: lambda n: {1: 1, 11: 1, 5: -1, 7: -1}.get(n % 12, 0)}


def sig(A, B, j):  # sigma^{A,B}(3^j), weight 3
    return sum(CH[A](3 ** (j - i)) * CH[B](3 ** i) * 9 ** i for i in range(j + 1))


def W(b, cls):
    w = Fr(0)
    for (A, B), y in Y.items():
        w += CH[B](cls) * sum(c * sig(A, B, b - {1: 0, 3: 1, 9: 2}[t]) for t, c in y.items() if 3 ** b % t == 0)
    return w


ok = True
for b in range(0, 201):
    for cls in ((1, 5) if b % 2 == 0 else (7, 11)):
        w = W(b, cls)
        if b >= 2:
            ok &= w == -(Fr((-1) ** b) + Fr(27, 7) * 9 ** (b - 1)) / 5
print(f"W(0, 1) = {W(0, 1)}, W(0, 5) = {W(0, 5)}, W(1, 7) = {W(1, 7)}, W(1, 11) = {W(1, 11)}; closed form for 2 <= b <= 200: {ok}")
print(f"|W(b+1)/W(b)| for b = 2, 3, 4, 59: {[float(abs(W(b + 1, 1 if (b + 1) % 2 == 0 else 7) / W(b, 1 if b % 2 == 0 else 7))) for b in (2, 3, 4, 59)]}")
print(f"9/pi^2 = {9 / pi ** 2:.8f}  (product over p >= 5 of 1 - p^-2, exact)")
# divisor bound
M = 2 * 10 ** 6
d = [0] * (M + 1)
for i in range(1, M + 1):
    for j in range(i, M + 1, i):
        d[j] += 1
best = max(((d[n] / n ** (1 / 3), n) for n in range(1, M + 1) if n % 2 and n % 3), key=lambda t: t[0])
print(f"max d(N')/N'^(1/3), N' <= {M}, gcd(N',6)=1: {best[0]:.5f} at N' = {best[1]}")
sup = 1.0
for p in (5, 7, 11, 13):
    sup *= max((e + 1) / p ** (e / 3) for e in range(0, 30))
print(f"theoretical sup over all N' (factors at 5, 7; >= 11 contribute <= 1): {sup:.5f} (<= 1.23)")
# thresholds
T2 = 9 / pi ** 2 * (1 - 1e-6)
S0, K = 1.2321429, 0.98974
worst = 0
for b in range(0, 20):
    for cls in ((1, 5) if b % 2 == 0 else (7, 11)):
        Ku = S0 if b == 0 else K * 3 ** b
        rho = Ku / (T2 * abs(float(W(b, cls))))
        N0 = int((1.23 * rho) ** 1.5 * 3 ** b) + 2
        worst = max(worst, N0)
        if b <= 3:
            print(f"  b = {b}, N' = {cls} mod 12: rho = {rho:.4f}, N0 = {N0}")
print(f"worst N0 = {worst} -> n >= {(worst - 1 + 3) // 4} (N = 4n+1 >= N0)")
