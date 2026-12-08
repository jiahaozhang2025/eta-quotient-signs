"""Review 6 scratch: per-arc test of the two negative-weight bounds of method_neg_finite.md, by quadrature.
(1) Ray L2 (and L1): int_{-inf}^{x0} |z|^a e^{A x} e^{B Re(1/z)} dx  <=  (k/(2 pi N)) N^{-a/2} D_t,
    D_t = c_a[Gamma(a+1)(2 pi sqrt s)^{-a} + s^{a/2}] + Z e^{8 pi mu r/s}(e^{2 pi r}-1), Z = (r^2/s + s)^{a/2}.
(2) Arc V: int_{-y1}^{y2} |z|^a dy  <=  (2/(Q+1)) Z N^{-a/2}.
Worst cases: every k in 1..Q, y2 in {1/(2Q), 1/(Q+1)}, several N, mu, a, (r, s)."""
from fractions import Fraction as Fr

import mpmath as mp

mp.mp.dps = 30


def ray_abs(a, A, B, x0, y2):
    g = lambda x: abs(mp.mpc(x, y2)) ** a * mp.exp(A * x) * mp.exp(B * x / (x * x + y2 * y2))
    return mp.quad(g, [-mp.inf, -1, 0, x0])


def main():
    worst1 = worst2 = 0
    nviol = 0
    cnt = 0
    for a in [mp.mpf(1) / 2, 1, mp.mpf(3) / 2, 2, mp.mpf(5) / 2, mp.mpf(9) / 2, mp.mpf(15) / 2]:
        ca = 1 if a <= 1 else mp.mpf(2) ** (a - 1)
        for r, s in [(Fr(1, 4), Fr(1)), (Fr(1, 8), Fr(1, 2)), (Fr(1, 2), Fr(2)), (Fr(1, 8), Fr(2)), (Fr(1, 2), Fr(1, 2))]:
            rr, ss = mp.mpf(r.numerator) / r.denominator, mp.mpf(s.numerator) / s.denominator
            Z = (rr * rr / ss + ss) ** (a / 2)
            for N in [mp.mpf(3), mp.mpf(20.5), mp.mpf(200), mp.mpf(3000)]:
                if N < ss:
                    continue
                Q = int(mp.floor(mp.sqrt(N / ss)))
                for mu in [mp.mpf(1) / 24, mp.mpf(23) / 24, mp.mpf(5)]:
                    Dt = ca * (mp.gamma(a + 1) * (2 * mp.pi * mp.sqrt(ss)) ** (-a) + ss ** (a / 2)) \
                        + Z * mp.exp(8 * mp.pi * mu * rr / ss) * (mp.exp(2 * mp.pi * rr) - 1)
                    for k in sorted({1, 2, max(1, Q // 2), Q}):
                        A = 2 * mp.pi * N / k
                        B = 2 * mp.pi * mu / k
                        x0 = k * rr / N
                        bound1 = k / (2 * mp.pi * N) * N ** (-a / 2) * Dt
                        for y2 in [mp.mpf(1) / (2 * Q), mp.mpf(1) / (Q + 1)]:
                            v = ray_abs(a, A, B, x0, y2)
                            cnt += 1
                            worst1 = max(worst1, v / bound1)
                            if v > bound1:
                                nviol += 1
                                print("ray bound violated", a, r, s, N, mu, k, y2, v, bound1)
                        # arc
                        y1 = y2 = mp.mpf(1) / (Q + 1)
                        J = mp.quad(lambda y: (x0 * x0 + y * y) ** (a / 2), [-y1, 0, y2])
                        bound2 = 2 / mp.mpf(Q + 1) * Z * N ** (-a / 2)
                        worst2 = max(worst2, J / bound2)
                        if J > bound2:
                            nviol += 1
                            print("arc bound violated", a, r, s, N, k, J, bound2)
    print(f"{cnt} ray cases: worst ratio {mp.nstr(worst1, 5)}; arc: worst ratio {mp.nstr(worst2, 5)}; violations {nviol}")


if __name__ == "__main__":
    main()
