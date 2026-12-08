"""Proof attempt for row 1^4 2^4 3^-2 (pattern +--, weight 3), which is holomorphic at every cusp.

g(tau) = G(4 tau) = eta(4t)^4 eta(8t)^4 / eta(12t)^2 = sum_n a(n) q^(4n+1) lies in M_3(Gamma0(144), chi_-4)
(Gordon-Hughes-Newman; holomorphic at every cusp by Ligozat). Write b(N) for its coefficients, N = 4n+1.

Method (all exact; write-up and cited theorems: proofs/holomorphic_residues.md, sections 3 and 5):
 1. V = span{T_m g : m in MS} (Hecke operators for gcd(m, 6) = 1) has dimension 10. For every prime 5 <= p <= 431,
    T_p V is contained in V, checked on coefficients 0..80. Two forms in M_3(Gamma0(144), chi) that agree up to q^72
    are equal (Sturm), so the containment is exact.
 2. T = T_5 + T_7/10 has 10 distinct eigenvalues on V, all in Q(sqrt(-3)). So g = sum_mu g_mu with T g_mu = t_mu g_mu,
    and each g_mu is an eigenvector of every T_p, p <= 431.
 3. Effective multiplicity one: two normalized eigenforms of M_3(Gamma0(144), chi) whose T_p-eigenvalues agree for all
    primes p <= 432, p not dividing 6, have equal 6-depleted forms. Those lie in M_3(Gamma0(864), chi), with Sturm bound
    3*1728/12 = 432. So each g_mu lies in one anemic eigenspace: it is an eigenvector of T_m for all gcd(m, 6) = 1, with
    the eigenvalues of one newform f, or of one Eisenstein series E^{A,B}.
    Hence, for odd N = 3^b N' with gcd(N', 6) = 1: g_mu(N) = lambda_mu(N') u_mu(b), where u_mu(b) = g_mu(3^b).
 4. Eisenstein mu (T_5 eigenvalue +-26): lambda(N') = sigma^{A,B}(N') = N'^2 B(N') T2(N'), T2(N') = sum_{e|N'} chi_-4(e)/e^2.
    u(b) = sum_{t in {1,3,9}} y_t sigma^{A,B}(3^b/t): the anemic eigenspace is span{E^{A,B}(t tau)}. y is solved from
    u(0..2) and checked on u(3..8).
    Cusp mu (|T_5 eigenvalue| <= 10): |lambda(N')| <= d(N') N' (Deligne). u(b) = sum_{t in {1,3,9}} c_t a_f(3^{b-t'}),
    and a_f(3^j) satisfies x_{j+1} = a x_j + 9 x_{j-1} (if 3 does not divide the level of f) or x_j = a^j (if it does),
    with |roots| <= 3. The recurrence is identified from u(1..8). This gives |u(b)| <= K_mu 3^b for all b.
 5. For odd N = 3^b N': b(N) = N'^2 T2(N') W(b, N' mod 12) + s(N) with |s(N)| <= d(N') N' sum_mu |u_mu(b)|.
    T2 >= prod_{p >= 5} (1 - p^-2) > 0.911 and d(N') <= 1.23 N'^(1/3) for gcd(N', 6) = 1. This gives the threshold;
    below it, a(n) is checked exactly.

Usage: python -P holo_row144.py
"""
import sys
import time
from fractions import Fraction as Fr
from math import gcd
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from flint import arb, fmpq, fmpq_mat, fmpq_poly, fmpz_poly  # noqa: E402
from holo_identity import CHI, divisors, eta_holomorphic  # noqa: E402
from signs import EtaCoeffs  # noqa: E402
from zero_proof import parse_row  # noqa: E402

K_WT = 3
CHAR = CHI[-4][1]
MS = [1, 5, 7, 11, 13, 17, 19, 23, 25, 29]
BCOEF = 80  # coefficients 0..80 compared (Sturm bound for Gamma0(144), weight 3: 72)
PMAX = 431  # all primes 5 <= p <= 431 (Sturm bound of the 6-depleted level 864: 432)
NEX = 250000  # exact a(n) for n <= NEX


def primes_upto(n):
    s = bytearray([1]) * (n + 1)
    s[0:2] = b"\x00\x00"
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(n + 1) if s[i]]


# ------------------------------------------------------------------ Q(sqrt(-3))
class Kq:
    """a + b*w, w = sqrt(-3), a, b rational."""
    __slots__ = ("a", "b")

    def __init__(self, a, b=0):
        self.a, self.b = Fr(a), Fr(b)

    def __add__(s, o):
        o = o if isinstance(o, Kq) else Kq(o)
        return Kq(s.a + o.a, s.b + o.b)
    __radd__ = __add__

    def __neg__(s):
        return Kq(-s.a, -s.b)

    def __sub__(s, o):
        return s + (-(o if isinstance(o, Kq) else Kq(o)))

    def __rsub__(s, o):
        return Kq(o) - s

    def __mul__(s, o):
        o = o if isinstance(o, Kq) else Kq(o)
        return Kq(s.a * o.a - 3 * s.b * o.b, s.a * o.b + s.b * o.a)
    __rmul__ = __mul__

    def inv(s):
        n = s.a * s.a + 3 * s.b * s.b
        return Kq(s.a / n, -s.b / n)

    def __truediv__(s, o):
        return s * (o if isinstance(o, Kq) else Kq(o)).inv()

    def __eq__(s, o):
        o = o if isinstance(o, Kq) else Kq(o)
        return s.a == o.a and s.b == o.b

    def __hash__(s):
        return hash((s.a, s.b))

    def is_zero(s):
        return s.a == 0 and s.b == 0

    def abs_arb(s):
        return (arb(fmpq(s.a.numerator, s.a.denominator)) ** 2
                + 3 * arb(fmpq(s.b.numerator, s.b.denominator)) ** 2).sqrt()

    def __repr__(s):
        return f"({s.a} + {s.b}*sqrt(-3))"


# ------------------------------------------------------------------ data
def load_g():
    E = EtaCoeffs(NEX + 2)
    a = E.coeffs(parse_row("1^4 2^4 3^-2"))
    a = [int(a[n]) for n in range(NEX + 1)]
    Nmax = 4 * NEX + 1
    g = [0] * (Nmax + 1)
    for n in range(NEX + 1):
        g[4 * n + 1] = a[n]
    return a, g


def v_coef(g, m, N):
    """(T_m g)(N) for gcd(m, 6) = 1."""
    if N == 0:  # constant term: sigma_{k-1,chi}(m) * g(0)
        return sum(CHAR(d) * d ** (K_WT - 1) for d in divisors(m)) * g[0]
    return sum(CHAR(d) * d ** (K_WT - 1) * g[m * N // (d * d)] for d in divisors(gcd(m, N)))


def Tp_of(vfun, p, N):
    """(T_p h)(N) = h(pN) + chi(p) p^(k-1) h(N/p), p prime not dividing 6."""
    s = vfun(p * N)
    if N % p == 0:
        s += CHAR(p) * p ** (K_WT - 1) * vfun(N // p)
    return s


class Basis:
    def __init__(self, g):
        self.g = g
        rows = [[v_coef(g, m, N) for N in range(BCOEF + 1)] for m in MS]
        self.rows = rows
        A = fmpq_mat(BCOEF + 1, len(MS), [rows[j][N] for N in range(BCOEF + 1) for j in range(len(MS))])
        R, rank = A.transpose().rref()
        if rank != len(MS):
            raise RuntimeError(f"T_m g not independent: rank {rank}")
        # pivot coefficient indices
        piv = []
        r = 0
        for c in range(BCOEF + 1):
            if r < rank and R[r, c] != 0:
                piv.append(c)
                r += 1
        self.piv = piv
        sub = fmpq_mat(len(MS), len(MS), [rows[j][N] for N in piv for j in range(len(MS))])
        self.subinv = sub.inv()
        self.A = A

    def coords(self, vec):
        """x with sum_j x_j v_j = vec on coefficients 0..BCOEF, or None if vec is not in V."""
        b = fmpq_mat(len(MS), 1, [vec[N] for N in self.piv])
        x = self.subinv * b
        full = self.A * x
        for N in range(BCOEF + 1):
            if full[N, 0] != vec[N]:
                return None
        return [Fr(int(x[j, 0].p), int(x[j, 0].q)) for j in range(len(MS))]


def hecke_matrix(B, p):
    cols = []
    for m in MS:
        vec = [Tp_of(lambda M: v_coef(B.g, m, M), p, N) for N in range(BCOEF + 1)]
        c = B.coords(vec)
        if c is None:
            return None
        cols.append(c)
    n = len(MS)
    return [[cols[j][i] for j in range(n)] for i in range(n)]  # M[i][j]: coordinate i of T_p v_j


def matvec(M, x):
    return [sum((M[i][j] * x[j] for j in range(len(x))), Kq(0)) for i in range(len(M))]


def roots_Q_sqrt_m3(M):
    """eigenvalues of the rational matrix M, all required to lie in Q(sqrt(-3))."""
    n = len(M)
    P = fmpq_mat(n, n, [fmpq(M[i][j].numerator, M[i][j].denominator) for i in range(n) for j in range(n)]).charpoly()
    den = 1
    for c in P.coeffs():
        den = den * int(c.q) // gcd(den, int(c.q))
    Z = fmpz_poly([int(c * den) for c in P.coeffs()])
    _, facs = Z.factor()
    roots = []
    for f, e in facs:
        if e != 1:
            raise RuntimeError("repeated eigenvalue")
        c = [Fr(int(x)) for x in f.coeffs()]
        if len(c) == 2:
            roots.append(Kq(-c[0] / c[1]))
        elif len(c) == 3:
            A2, B1, C0 = c[2], c[1], c[0]
            disc = B1 * B1 - 4 * A2 * C0
            r2 = -disc / 3  # disc = -3 r^2
            num, den2 = r2.numerator, r2.denominator
            from math import isqrt
            if r2 < 0 or isqrt(num) ** 2 != num or isqrt(den2) ** 2 != den2:
                raise RuntimeError(f"eigenvalue not in Q(sqrt(-3)): {f}")
            r = Fr(isqrt(num), isqrt(den2))
            for s in (1, -1):
                roots.append(Kq(-B1 / (2 * A2), s * r / (2 * A2)))
        else:
            raise RuntimeError(f"factor of degree {len(c) - 1}")
    return roots


def sigma(A, B, n):
    """sum_{d | n} A(n/d) B(d) d^(k-1); closed form on powers of 3 (no trial division)."""
    a, b = CHI[A][1], CHI[B][1]
    j, m = 0, n
    while m % 3 == 0:
        m //= 3
        j += 1
    if m == 1:
        return sum(a(3 ** (j - i)) * b(3 ** i) * 3 ** (i * (K_WT - 1)) for i in range(j + 1))
    return sum(a(n // d) * b(d) * d ** (K_WT - 1) for d in divisors(n))


def main():
    t0 = time.time()
    out = []

    def say(s):
        print(s, flush=True)
        out.append(s)
    row = parse_row("4^4 8^4 12^-2")
    # hypotheses (review 5, note 6): Sturm constants, GHN conditions, character, Ligozat holomorphy
    mu144 = 144 * Fr(3, 2) * Fr(4, 3)
    assert BCOEF >= K_WT * mu144 / 12, "BCOEF below the Sturm bound of Gamma0(144)"
    mu864 = 864 * Fr(3, 2) * Fr(4, 3)
    assert PMAX + 1 >= K_WT * mu864 / 12 and all(p > PMAX for p in primes_upto(int(K_WT * mu864 / 12)) if p > PMAX),         "PMAX below the Sturm bound of the depleted level 864"
    assert all(144 % dl == 0 for dl, _ in row)
    assert sum(dl * e for dl, e in row) % 24 == 0 and sum((144 // dl) * e for dl, e in row) % 24 == 0
    assert sum(e for _, e in row) == 2 * K_WT
    s_num = 1
    s_den = 1
    for dl, e in row:
        if e > 0:
            s_num *= dl ** e
        else:
            s_den *= dl ** (-e)
    # character ((-1)^k s / d): s = 2^16/3^2 is a rational square, so it is (-1/d) = chi_-4(d)
    from math import isqrt
    assert isqrt(s_num) ** 2 == s_num and isqrt(s_den) ** 2 == s_den and K_WT % 2 == 1
    hol = eta_holomorphic(row, 144)
    assert hol, "g not holomorphic at every cusp"
    say(f"g = eta(4t)^4 eta(8t)^4/eta(12t)^2 in M_3(Gamma0(144), chi_-4): GHN conditions and Ligozat holomorphy: {hol}")
    a, g = load_g()
    say(f"exact a(n), n <= {NEX}  ({time.time() - t0:.0f}s)")
    B = Basis(g)
    say(f"V = span T_m g, m in {MS}: dimension {len(MS)}")
    mats = {}
    ps = [p for p in primes_upto(PMAX) if p > 3]
    for p in ps:
        Mp = hecke_matrix(B, p)
        if Mp is None:
            say(f"T_{p} V not contained in V  => NOT PROVED")
            return False
        mats[p] = Mp
    say(f"T_p V in V for all {len(ps)} primes 5 <= p <= {PMAX}  ({time.time() - t0:.0f}s)")
    n = len(MS)
    T = [[mats[5][i][j] + mats[7][i][j] / 10 for j in range(n)] for i in range(n)]
    ts = roots_Q_sqrt_m3(T)
    if len(set(ts)) != n:
        raise RuntimeError("T has a repeated eigenvalue")
    say(f"T = T_5 + T_7/10 has {n} distinct eigenvalues in Q(sqrt(-3))")
    TK = [[Kq(x) for x in r] for r in T]
    e1 = [Kq(1)] + [Kq(0)] * (n - 1)
    comps = []
    for mu in ts:
        x = e1
        for nu in ts:
            if nu == mu:
                continue
            Tx = matvec(TK, x)
            x = [(Tx[i] - nu * x[i]) / (mu - nu) for i in range(n)]
        comps.append((mu, x))
    tot = [sum((c[1][i] for c in comps), Kq(0)) for i in range(n)]
    assert all(tot[i] == e1[i] for i in range(n))
    # eigenvalues of T_p on each component
    info = []
    for mu, x in comps:
        Tx = matvec(TK, x)
        assert all(Tx[i] == mu * x[i] for i in range(n))
        lam = {}
        for p in (5, 7, 11, 13):
            Mx = matvec([[Kq(y) for y in r] for r in mats[p]], x)
            j = next(i for i in range(n) if not x[i].is_zero())
            l = Mx[j] / x[j]
            assert all(Mx[i] == l * x[i] for i in range(n))
            lam[p] = l
        info.append((mu, x, lam))
    # u(b) = g_mu(3^b) and g_mu(N) for checks
    BMAX = 8

    def comp_coef(x, N):
        return sum((x[j] * Kq(v_coef(g, MS[j], N)) for j in range(n)), Kq(0))
    eis, cusp = [], []
    pairs = {(26, -48): (1, -4), (26, 48): (-4, 1), (-26, -48): (-3, 12), (-26, 48): (12, -3)}
    for mu, x, lam in info:
        u = [comp_coef(x, 3 ** b) for b in range(BMAX + 1)]
        l5, l7 = lam[5], lam[7]
        if l5.b == 0 and abs(l5.a) == 26:
            AB = pairs[(int(l5.a), int(l7.a))]
            eis.append((AB, u, x))
        else:
            if l5.abs_arb() > 10:
                raise RuntimeError("cusp eigenvalue violates Deligne at p = 5")
            cusp.append((lam, u, x))
    say(f"components: {len(eis)} Eisenstein {sorted(AB for AB, _, _ in eis)}, {len(cusp)} cuspidal")
    # ---- Eisenstein: y_t from u(0..2), check u(3..8); 3-adic expansion for all b
    eis_y = {}
    for AB, u, x in eis:
        A, Bc = AB
        uv = CHI[A][0] * CHI[Bc][0]
        ts3 = [t for t in (1, 3, 9) if 144 % (uv * t) == 0]
        y = {}
        for b in range(3):
            t = 3 ** b
            if t in ts3:
                acc = u[b] - sum((y[s] * sigma(A, Bc, 3 ** b // s) for s in y), Kq(0))
                y[t] = acc / sigma(A, Bc, 1)
        for b in range(BMAX + 1):
            pred = sum((y[s] * sigma(A, Bc, 3 ** b // s) for s in y if (3 ** b) % s == 0), Kq(0))
            if not pred == u[b]:
                raise RuntimeError(f"Eisenstein 3-adic structure fails for {AB} at b={b}")
        for s in y:
            assert y[s].b == 0
        eis_y[AB] = {s: y[s].a for s in y}
        say(f"  Eisenstein {AB}: u(b) = sum_t y_t sigma(3^b/t), y = {eis_y[AB]}")
    # ---- cusp: identify the 3-power recurrence and bound |u(b)| <= K 3^b
    cusp_bounds = []
    for lam, u, x in cusp:
        cands = []
        # case A: u(b+1) = a u(b) + 9 u(b-1) for b >= 2
        if not u[2].is_zero():
            aA = (u[3] - 9 * u[1]) / u[2]
            if all(u[b + 1] == aA * u[b] + 9 * u[b - 1] for b in range(2, BMAX)):
                cands.append(("A", aA))
        else:
            if all(u[b].is_zero() for b in range(1, BMAX + 1)):
                cands.append(("zero", Kq(0)))
        # case B: u(b+1) = a u(b) for b >= 2
        if not u[2].is_zero():
            aB = u[3] / u[2]
            if all(u[b + 1] == aB * u[b] for b in range(2, BMAX)):
                cands.append(("B", aB))
        elif all(u[b].is_zero() for b in range(3, BMAX + 1)):
            cands.append(("B0", Kq(0)))
        if not cands:
            say(f"  cusp {lam}: no admissible 3-power recurrence  => NOT PROVED")
            return False
        Kmu = arb(0)
        desc = []
        for kind, aa in cands:
            u1b, u2b = u[1].abs_arb() / 3, u[2].abs_arb() / 9
            first2 = u1b.upper() if u1b.upper() > u2b.upper() else u2b.upper()  # max of upper endpoints
            if kind == "zero":
                Kb = arb(0)
            elif kind == "B0":
                Kb = first2  # u(b) = 0 for b >= 3
            elif kind == "B":
                if aa.abs_arb() > 3:
                    continue  # impossible by Deligne/Atkin-Li; cannot be the true structure
                Kb = first2  # b = 1, 2 exact; b >= 2: |u(b)| = |u2| |a|^(b-2) <= |u2| 3^(b-2)
            else:
                # roots of x^2 - a x - 9; Deligne: both of absolute value 3
                ar = aa.abs_arb()
                if not (aa.a == 0) or ar > 6:
                    continue
                if ar < 6:
                    # u(b) = A al^(b-1) + B be^(b-1) (b >= 1), al, be = (a +- sqrt(a^2+36))/2, a = i*beta
                    beta = arb(fmpq(aa.b.numerator, aa.b.denominator)) * arb(3).sqrt()  # a = i beta
                    r = (36 - beta * beta).sqrt()
                    # al = (r + i beta)/2, be = (-r + i beta)/2, al - be = r;  u1 = A + B, u2 = A al + B be
                    # A = (u2 - be u1)/r, B = (al u1 - u2)/r, |al| = |be| = 3: |A| + |B| <= (2|u2| + 6|u1|)/r
                    u1, u2 = u[1].abs_arb(), u[2].abs_arb()
                    if not r > 0:
                        Kb = None
                    else:
                        Kb = (2 * u2 + 6 * u1) / (3 * r)  # |u(b)| <= (|A|+|B|) 3^(b-1)
                else:
                    Kb = None
                if Kb is None:
                    say("  double root at |a| = 6: not handled  => NOT PROVED")
                    return False
            if Kb.upper() > Kmu:  # max over admissible candidates (upper endpoints)
                Kmu = Kb.upper()
            desc.append(kind)
        # small b handled exactly
        cusp_bounds.append((lam, u, Kmu))
        say(f"  cusp T5={lam[5]} T7={lam[7]}: recurrence {desc}, |u(b)| <= {Kmu.upper().str(5)} * 3^b for b >= 1;"
            f" |u(0)| = {u[0].abs_arb().str(5)}")
    # ---- main inequality
    T2min = arb(1)
    for p in primes_upto(10 ** 6)[2:]:
        T2min *= 1 - arb(1) / (p * p)
    T2min *= arb("0.999999")  # tail p > 10^6: prod (1 - p^-2) >= 1 - 1/10^6
    say(f"T2(N') >= {T2min.lower().str(6)}; d(N') <= 1.23 N'^(1/3) for gcd(N', 6) = 1")
    want = {0: 1, 1: -1, 2: -1}  # sign of a(n) by n mod 3
    worstN = 0
    for bb in range(0, 60):
        for cls in (1, 5, 7, 11):
            if cls % 4 != (1 if bb % 2 == 0 else 3):
                continue  # N' = (-1)^b mod 4
            Nmod12 = (pow(3, bb, 12) * cls) % 12
            nres = ((Nmod12 - 1) // 4) % 3
            W = Fr(0)
            for (A, Bc), y in eis_y.items():
                sg = sum(y[s] * sigma(A, Bc, 3 ** bb // s) for s in y if (3 ** bb) % s == 0)
                W += CHI[Bc][1](cls) * sg
            if bb >= 2:  # closed form (derived in holomorphic_residues.md section 3, step 6) - valid for every b >= 2
                assert W == -(Fr((-1) ** bb) + Fr(27, 7) * 9 ** (bb - 1)) / 5, (bb, W)
            if W == 0 or (W > 0) != (want[nres] > 0):
                say(f"  b={bb}, N' = {cls} mod 12: Eisenstein main term {W} has the wrong sign  => NOT PROVED")
                return False
            if bb == 0:
                Ku = sum((c[1][0].abs_arb() for c in cusp_bounds), arb(0))
            else:
                Ku = sum((c[2] for c in cusp_bounds), arb(0)) * arb(3) ** bb
            rho = Ku / (T2min * abs(arb(fmpq(W.numerator, W.denominator))))
            # need N' > rho d(N'), sufficient: N' > (1.23 rho)^(3/2)
            Np = (arb("1.23") * rho) ** arb(1.5)
            N0 = int((Np * arb(3) ** bb).upper().ceil().unique_fmpz()) + 1
            worstN = max(worstN, N0)
            last = (bb, Np)
    # b >= 60: W(b) = -((-1)^b + 27*9^(b-1)/7)/5 < 0, and rho(b) = Kc 3^b/(T2 |W(b)|) shrinks by a factor < 1/2 per
    # step for b >= 2 (numerator x3, |W| x >8.7). At b = 59 the bound on N' is already < 1, so every N' >= 1 qualifies.
    assert last[0] == 59 and last[1] < 1, last
    nthr = -(-(worstN - 1) // 4)  # smallest n with 4n+1 >= worstN
    say(f"asymptotic part: sign correct for all N = 4n+1 >= {worstN} (n >= {nthr})")
    if nthr > NEX:
        say("threshold beyond the exact range  => NOT PROVED")
        return False
    bad = [n for n in range(NEX + 1) if (a[n] > 0) != (want[n % 3] > 0) or a[n] == 0]
    say(f"exact check n <= {NEX}: {len(bad)} violations")
    ok = not bad
    say(f"=> {'PROVED' if ok else 'NOT PROVED'}  ({time.time() - t0:.0f}s)")
    return ok


if __name__ == "__main__":
    main()
