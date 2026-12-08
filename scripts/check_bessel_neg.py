"""Computer checks for method_neg_finite.md (not part of the proof; the facts are standard).
1. Schlaefli (Lemma A of method_pos.md) for NEGATIVE weight: (1/2 pi i) int_H z^{-w} e^{Az + B/z} dz
   = (A/B)^{(w-1)/2} I_{w-1}(2 sqrt(AB)), on the contour L1 + V + L2 actually used (rays at Im z = -y1, +y2).
   Small AB is used so that I_{w-1} and I_{1-w} differ visibly.
2. I_{-nu} = I_nu + (2/pi) sin(nu pi) K_nu, and K_{m+1/2}(y) = sqrt(pi/(2y)) e^{-y} P_m(y)."""
from math import factorial

import mpmath as mp

mp.mp.dps = 30


def hankel(w, A, B, x0, y1, y2):
    f = lambda z: z ** (-w) * mp.exp(A * z + B / z)  # principal branch, cut on (-inf, 0]
    L1 = mp.quad(lambda x: f(mp.mpc(x, -y1)), [-mp.inf, -1, 0, x0])            # left to right below
    V = mp.quad(lambda y: f(mp.mpc(x0, y)), [-y1, 0, y2]) * 1j                  # upward
    L2 = -mp.quad(lambda x: f(mp.mpc(x, y2)), [-mp.inf, -1, 0, x0])            # right to left above
    return (L1 + V + L2) / (2j * mp.pi)


worst = 0
for w in [mp.mpf(-1) / 2, -1, mp.mpf(-3) / 2, -2, mp.mpf(-5) / 2, mp.mpf(-7) / 2, mp.mpf(-15) / 2]:
    for A, B, x0, y1, y2 in [(1, 0.3, 0.2, 0.15, 0.25), (3, 0.05, 0.1, 0.4, 0.3), (0.7, 1.1, 0.5, 0.2, 0.2)]:
        lhs = hankel(w, A, B, x0, y1, y2)
        y = 2 * mp.sqrt(A * B)
        rhs = (mp.mpf(A) / B) ** ((w - 1) / 2) * mp.besseli(w - 1, y)
        other = (mp.mpf(A) / B) ** ((w - 1) / 2) * mp.besseli(1 - w, y)
        rel = abs(lhs - rhs) / abs(rhs)
        worst = max(worst, rel)
        print(f"w={float(w):5.1f} A={A} B={B}: loop={mp.nstr(lhs.real, 15)} (imag {mp.nstr(lhs.imag, 3)})  "
              f"I_(w-1) form={mp.nstr(rhs, 15)}  I_(1-w) form={mp.nstr(other, 8)}  rel.err={mp.nstr(rel, 3)}")
print("worst relative error (Schlaefli):", mp.nstr(worst, 3))
assert worst < 1e-12

mp.mp.dps = 60  # I_{-nu}(0.3) ~ 1e9 while I_nu(0.3) ~ 1e-14 for nu = 8.5: the check below cancels
worst = 0
for m in range(0, 9):
    nu = m + mp.mpf(1) / 2
    for y in [0.3, 1, 2.56, 7, 30]:
        Pm = sum(mp.mpf(factorial(m + j)) / (factorial(j) * factorial(m - j)) / (2 * mp.mpf(y)) ** j for j in range(m + 1))
        K = mp.sqrt(mp.pi / (2 * y)) * mp.exp(-y) * Pm
        e1 = abs(K - mp.besselk(nu, y)) / mp.besselk(nu, y)
        e2 = abs(mp.besseli(-nu, y) - mp.besseli(nu, y) - 2 / mp.pi * mp.sin(nu * mp.pi) * mp.besselk(nu, y)) / mp.besselk(nu, y)
        worst = max(worst, e1, e2)
for n in range(1, 9):
    for y in [0.3, 2, 9]:
        worst = max(worst, abs(mp.besseli(-n, y) - mp.besseli(n, y)))
print("worst relative error (connection formula, K_{m+1/2} closed form, I_{-n} = I_n):", mp.nstr(worst, 3))
assert worst < 1e-20
