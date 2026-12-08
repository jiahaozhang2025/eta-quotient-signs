"""Print the eigencomponent data behind the proof of row 1^4 2^4 3^-2 (holo_row144.py), for the paper's table.

This script does not prove anything by itself and does not change holo_row144.py: it recomputes the same span V,
the same Hecke matrices and the same decomposition g = sum_j g_j (with the functions of holo_row144.py), and prints
for each component j: the eigenvalues of T_5, T_7, T_11, T_13, the values u_j(b) = g_j(3^b) for b <= 4, and both
3-power candidates (case A: u(b+1) = a u(b) + 9 u(b-1); case B: u(b+1) = a u(b), for b >= 2) with |a|.
Output: ../data/holo_row144_components.log

Usage: python -P holo_row144_data.py
"""
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import holo_row144 as H  # noqa: E402
from holo_row144 import Basis, Kq, hecke_matrix, load_g, matvec, primes_upto, roots_Q_sqrt_m3, v_coef  # noqa: E402


def main():
    t0 = time.time()
    lines = []

    def say(s):
        print(s, flush=True)
        lines.append(s)
    a, g = load_g()
    B = Basis(g)
    ps = [p for p in primes_upto(H.PMAX) if p > 3]
    mats = {}
    for p in ps:
        Mp = hecke_matrix(B, p)
        assert Mp is not None
        mats[p] = Mp
    n = len(H.MS)
    T = [[mats[5][i][j] + mats[7][i][j] / 10 for j in range(n)] for i in range(n)]
    ts = roots_Q_sqrt_m3(T)
    TK = [[Kq(x) for x in r] for r in T]
    e1 = [Kq(1)] + [Kq(0)] * (n - 1)
    say(f"row 1^4 2^4 3^-2: g = eta(4t)^4 eta(8t)^4/eta(12t)^2 = sum_D b(D) q^D, D = 4n+1; V = span T_m g, m in {H.MS}")
    say("w = sqrt(-3).  Components g_j: eigenvalues, u_j(b) = g_j(3^b), 3-power candidates")
    tot_u0 = []
    for mu in ts:
        x = e1
        for nu in ts:
            if nu == mu:
                continue
            Tx = matvec(TK, x)
            x = [(Tx[i] - nu * x[i]) / (mu - nu) for i in range(n)]
        lam = {}
        for p in (5, 7, 11, 13):
            Mx = matvec([[Kq(y) for y in r] for r in mats[p]], x)
            j = next(i for i in range(n) if not x[i].is_zero())
            lam[p] = Mx[j] / x[j]
            assert all(Mx[i] == lam[p] * x[i] for i in range(n))
        u = [sum((x[j] * Kq(v_coef(g, H.MS[j], 3 ** b)) for j in range(n)), Kq(0)) for b in range(9)]
        tot_u0.append(u[0])
        kind = "Eisenstein" if (lam[5].b == 0 and abs(lam[5].a) == 26) else "cusp"
        say(f"[{kind}] T5={lam[5]} T7={lam[7]} T11={lam[11]} T13={lam[13]}")
        say("    u(0..4) = " + ", ".join(str(v) for v in u[:5]))
        if kind == "cusp":
            if not u[2].is_zero():
                aA = (u[3] - 9 * u[1]) / u[2]
                fitA = all(u[b + 1] == aA * u[b] + 9 * u[b - 1] for b in range(2, 8))
                aB = u[3] / u[2]
                fitB = all(u[b + 1] == aB * u[b] for b in range(2, 8))
                say(f"    case A: a = {aA}, |a| = {aA.abs_arb().str(6)}, fits u(1..8): {fitA}")
                say(f"    case B: a = {aB}, |a| = {aB.abs_arb().str(6)}, fits u(1..8): {fitB}")
            else:
                say(f"    u(2) = 0; u(1..8) all zero: {all(v.is_zero() for v in u[1:])}")
    s = sum(tot_u0, Kq(0))
    say(f"sum_j u_j(0) = {s} (must equal b(1) = a(0) = 1)")
    say(f"done ({time.time() - t0:.0f}s)")
    out = Path(__file__).resolve().parent.parent / "data" / "holo_row144_components.log"
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
