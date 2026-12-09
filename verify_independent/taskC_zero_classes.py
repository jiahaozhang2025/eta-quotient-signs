"""Task C: independent check of Proposition prop:zero / Computation comp:zero (Section 6) for rows whose
pattern contains a 0, written from writeup/sec/s6_zero.tex only.

For a row with period P and a class r with s_r = 0:
 1. search Gamma' = Gamma_0(M) cap Gamma_1(Q') in the paper's list (M = lcm(L,P^2) t, Q' = P u,
    t,u in {1,2,3,4,6,8,12,24}, Q' | M, Q' >= 3, ordered by index; ties broken by (M, Q')), enumerate the
    right cosets by bottom rows mod M modulo U (Lemma schreier), check their number is kappa, form the Schreier
    generators g_x sigma g_{x sigma}^{-1}, check they lie in Gamma', and check chi_j = 1 on all of them
    for 1 <= j < P (exact Dedekind sums by reciprocity); first group that passes is used;
 2. cusp classes = orbits of cosets under right multiplication by T and -I; for every class other than
    that of infinity, with representative a/c (c >= 1), every C_lambda of eq. (Clambda) is 0, decided exactly
    in a cyclotomic field;
 3. a(n) = 0 for all n = r (mod P) with n + alpha <= max(0, w kappa/12), from the exact coefficients
    (recomputed here with taskA's routine).
Usage: python taskC_zero_classes.py [--maxindex 20000] [--rows sym1;sym2]
"""
import argparse
import csv
import os
import sys
import time
from fractions import Fraction as Fr
from math import gcd

from common import HERE, ROOT, low_priority, parse_row, lcm

low_priority()

from flint import fmpz_poly  # noqa: E402
from etaq import Quotient, rat_sqrt, sqrt_level, sqrt_poly, poly_from_exps, cyclo  # noqa: E402


# ------------------------------------------------------------- Dedekind sums by reciprocity
def ded(h, k):
    """s(h,k) for k >= 1, gcd(h,k) = 1, by reciprocity (exact)."""
    assert k >= 1
    h %= k
    sign = 1
    acc = Fr(0)
    while True:
        if k == 1 or h == 0:
            return acc
        # s(h,k) = -s(k,h) - 1/4 + (h/k + 1/(hk) + k/h)/12
        acc += sign * (Fr(-1, 4) + Fr(h * h + 1 + k * k, 12 * h * k))
        sign = -sign
        h, k = k % h, h


def _check_ded():
    from etaq import dedekind
    for k in range(1, 40):
        for h in range(-40, 40):
            if gcd(h, k) == 1:
                assert ded(h, k) == dedekind(h % k, k), (h, k)


# ------------------------------------------------------------- group Gamma_0(M) cap Gamma_1(Q')
def primes_of(n):
    ps, p = [], 2
    while p * p <= n:
        if n % p == 0:
            ps.append(p)
            while n % p == 0:
                n //= p
        p += 1
    if n > 1:
        ps.append(n)
    return ps


def phi(n):
    r = n
    for p in primes_of(n):
        r = r // p * (p - 1)
    return r


def index_formula(M, Qp):
    v = Fr(M)
    for p in primes_of(M):
        v *= Fr(p + 1, p)
    return int(v) * phi(Qp)


def matmul(A, B):
    return (A[0] * B[0] + A[1] * B[2], A[0] * B[1] + A[1] * B[3],
            A[2] * B[0] + A[3] * B[2], A[2] * B[1] + A[3] * B[3])


def inv(A):
    a, b, c, d = A
    return (d, -b, -c, a)


S = (0, -1, 1, 0)
Tm = (1, 1, 0, 1)


def lift(c, d, M):
    """SL2(Z) matrix with bottom row = (c,d) mod M."""
    c0 = c if c != 0 else M
    t = 0
    while gcd(c0, d + t * M) != 1:
        t += 1
    d0 = d + t * M
    # a d0 - b c0 = 1
    g, x, y = egcd(d0, c0)
    assert g == 1
    a, b = x, -y
    assert a * d0 - b * c0 == 1
    return (a, b, c0, d0)


def egcd(a, b):
    if b == 0:
        return (a, 1, 0) if a >= 0 else (-a, -1, 0)
    g, x, y = egcd(b, a % b)
    return g, y, x - (a // b) * y


class CosetSpace:
    def __init__(self, M, Qp):
        self.M, self.Qp = M, Qp
        U = [u for u in range(1, M) if gcd(u, M) == 1 and u % Qp == 1 % Qp]
        if M == 1:
            U = [0]
        self.U = U
        from array import array
        canon = array("i", [-1]) * (M * M)
        reps = []
        for c in range(M):
            gc = gcd(c, M)
            for d in range(M):
                if canon[c * M + d] >= 0 or gcd(gc, d) != 1:
                    continue
                idx = len(reps)
                for u in U:
                    canon[((u * c) % M) * M + (u * d) % M] = idx
                reps.append((c, d))
        self.canon = canon
        self.reps = reps
        self.mats = [lift(c, d, M) for c, d in reps]
        # make the coset of the identity have representative I
        idI = canon[0 * M + 1 % M]
        self.mats[idI] = (1, 0, 0, 1)
        self.idI = idI

    def coset_of(self, g):
        return self.canon[(g[2] % self.M) * self.M + g[3] % self.M]

    def in_group(self, g):
        a, b, c, d = g
        return c % self.M == 0 and (d - 1) % self.Qp == 0 and a * d - b * c == 1

    def schreier(self):
        gens = []
        for x, gx in enumerate(self.mats):
            for sg in (S, Tm):
                h = matmul(gx, sg)
                y = self.coset_of(h)
                gam = matmul(h, inv(self.mats[y]))
                gens.append(gam)
        return gens

    def cusp_classes(self):
        n = len(self.mats)
        parent = list(range(n))

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x
        for x, gx in enumerate(self.mats):
            for h in (matmul(gx, Tm), (-gx[0], -gx[1], -gx[2], -gx[3])):
                y = self.coset_of(h)
                a, b = find(x), find(y)
                if a != b:
                    parent[a] = b
        cls = {}
        for x in range(n):
            cls.setdefault(find(x), []).append(x)
        return list(cls.values())


def chi_exponent(e, P, gam, j):
    """chi_j(gamma) = exp(pi i * X); returns X (rational) for c != 0, 0 for c = 0."""
    a, b, c, d = gam
    if c == 0:
        return Fr(0)
    if c < 0:
        a, b, c, d = -a, -b, -c, -d
    X = Fr(0)
    for dl, ex in e.items():
        assert c % dl == 0
        cd = c // dl
        assert (j * c) % P == 0
        X += ex * (ded(d, cd) - ded(d - j * c // P, cd))
    return X


# ------------------------------------------------------------- C_lambda
def C_lambda_all_zero(Q, P, r, a, c):
    """for the cusp a/c (c >= 1): all C_lambda of eq. (Clambda) vanish? returns (bool, number of lambdas)."""
    e = Q.e
    w = Q.w
    by_lam = {}
    for j in range(P):
        x = Fr(a, c) + Fr(j, P)
        kj = x.denominator
        hj = x.numerator % kj
        g = gcd(kj, Q.L)
        # base phase -sum e_d s(h_d,k_d) and theta parts
        base = Fr(0)
        th = []
        for d, ex in e.items():
            gd = gcd(d, kj)
            hd, kd = d * hj // gd, kj // gd
            base -= ex * ded(hd, kd)
            hdp = 0 if kd == 1 else (-pow(hd, -1, kd)) % kd
            th.append(Fr(hdp, kd))
        for jv, mu, ct in Q.princ[g]:
            if ct == 0:
                continue
            lam = mu * c / (kj * kj)
            phase = base + 2 * sum(jj * t for jj, t in zip(jv, th)) - Fr(2 * j * r, P)
            amp2 = Q.rho_sq(kj) * Fr(kj, c) ** (-2 * w)      # (rho_k (k/c)^{-w})^2
            by_lam.setdefault(lam, []).append((amp2, ct, phase))
    for lam, items in by_lam.items():
        if not exact_zero(items):
            return False, len(by_lam), lam
    return True, len(by_lam), None


def exact_zero(items):
    N = 1
    proc = []
    for amp2, ct, phase in items:
        u, m = rat_sqrt(amp2)
        N = lcm(N, 2 * phase.denominator)
        N = lcm(N, sqrt_level(m))
        proc.append((u * ct, m, phase))
    den = 1
    for u, m, ph in proc:
        den = lcm(den, u.denominator)
    total = fmpz_poly([0])
    Phi = cyclo(N)
    # group by radical to save multiplications
    by_m = {}
    for u, m, ph in proc:
        x = ph * N / 2
        assert x.denominator == 1
        by_m.setdefault(m, []).append((x.numerator % N, int(u * den)))
    for m, lst in by_m.items():
        Sp = poly_from_exps(lst, N)
        total = (total + (Sp * sqrt_poly(m, N)) % Phi) % Phi
    return total.is_zero()


# ------------------------------------------------------------- driver
def find_group(Q, P, maxindex, log, force=None):
    L = Q.L
    base = lcm(L, P * P)
    cands = []
    for t in (1, 2, 3, 4, 6, 8, 12, 24):
        for u in (1, 2, 3, 4, 6, 8, 12, 24):
            M, Qp = base * t, P * u
            if M % Qp or Qp < 3:
                continue
            cands.append((index_formula(M, Qp), M, Qp))
    cands = sorted(set(cands))
    if force is not None:
        # use only the given group (it must belong to the paper's list); any group passing the checks suffices
        cands = [c for c in cands if (c[1], c[2]) == force]
        assert cands, "forced group not in the list"
        maxindex = max(maxindex, cands[0][0])
    for kappa, M, Qp in cands:
        if kappa > maxindex:
            return None, f"no group of index <= {maxindex} found"
        cs = CosetSpace(M, Qp)
        assert len(cs.reps) == kappa, (M, Qp, len(cs.reps), kappa)
        gens = cs.schreier()
        assert all(cs.in_group(gm) for gm in gens)
        ok = True
        for gm in gens:
            for j in range(1, P):
                X = chi_exponent(Q.e, P, gm, j)
                if X % 2 != 0:
                    ok = False
                    break
            if not ok:
                break
        log(f"   try M={M} Q'={Qp} kappa={kappa}: chi_j trivial on {len(gens)} Schreier generators: {ok}")
        if ok:
            return cs, None
    return None, "no group in list works"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--maxindex", type=int, default=20000)
    ap.add_argument("--rows", default="")
    ap.add_argument("--tag", default="all")
    ap.add_argument("--group", default="", help="M,Q' : skip the search and test only this group")
    args = ap.parse_args()
    force = tuple(int(x) for x in args.group.split(",")) if args.group else None
    _check_ded()
    sys.path.insert(0, HERE)
    from taskA_exact_signs import series_F
    rows = list(csv.DictReader(open(os.path.join(ROOT, "data", "predict_v2025.csv"))))
    rows = [r for r in rows if "0" in r["pattern"]]
    if args.rows:
        want = set(args.rows.split(";"))
        rows = [r for r in rows if r["row"] in want]
    logf = open(os.path.join(HERE, f"taskC_{args.tag}.log"), "w")

    def log(s):
        print(s)
        logf.write(s + "\n")
        logf.flush()
    log(f"Task C: {len(rows)} rows with a 0 in the pattern, max index {args.maxindex}")
    out = []
    t00 = time.time()
    for rw in rows:
        t0 = time.time()
        sym, pat = rw["row"], rw["pattern"]
        P = len(pat)
        Q = Quotient(sym, K0=1)
        log(f"{sym}  P={P} pattern {pat} w={Q.w} alpha={Q.alpha}")
        cs, err = find_group(Q, P, args.maxindex, log, force)
        if cs is None:
            log(f"   NOT CHECKED: {err}")
            out.append({"row": sym, "status": "not checked", "note": err})
            continue
        kappa = len(cs.reps)
        classes = cs.cusp_classes()
        zr = [r for r in range(P) if pat[r] == "0"]
        ok2 = True
        nl = 0
        for cl in classes:
            if cs.idI in cl:
                continue
            # representative with c >= 1
            g = cs.mats[cl[0]]
            a, c = g[0], g[2]
            if c < 0:
                a, c = -a, -c
            assert c >= 1
            for r in zr:
                z, nlam, bad = C_lambda_all_zero(Q, P, r, a, c)
                nl += nlam
                if not z:
                    ok2 = False
                    log(f"   ERROR: C_lambda != 0 at cusp {a}/{c}, r={r}, lambda={bad}")
        # non-vacuity (mutation) test: for the first class with s_r != 0, some C_lambda must be nonzero
        rnz = next(r for r in range(P) if pat[r] != "0")
        nz_found = False
        for cl in classes:
            if cs.idI in cl:
                continue
            g = cs.mats[cl[0]]
            a, c = g[0], g[2]
            if c < 0:
                a, c = -a, -c
            z, nlam, bad = C_lambda_all_zero(Q, P, rnz, a, c)
            if not z:
                nz_found = True
                break
        log(f"   control: class r={rnz} (s_r={pat[rnz]}) has a nonzero C_lambda at some cusp: {nz_found}")
        bound = max(Fr(0), Q.w * kappa / 12)
        nmax = 0
        while nmax + 1 + Q.alpha <= bound:
            nmax += 1
        if bound > 10000:
            log("   bound too large")
        co = series_F(Q.e, max(nmax, 1))
        ok3 = True
        nchk = 0
        for r in zr:
            for n in range(r, nmax + 1, P):
                if n + Q.alpha <= bound:
                    nchk += 1
                    if co[n] != 0:
                        ok3 = False
                        log(f"   ERROR: a({n}) = {co[n]} != 0")
        status = "OK" if ok2 and ok3 else "FAIL"
        log(f"   {status}: group M={cs.M} Q'={cs.Qp} kappa={kappa} cusps={len(classes)}; zero classes {zr}; "
            f"C_lambda tests: {nl} lambdas all 0: {ok2}; bound max(0,w kappa/12)={bound}, {nchk} coefficients "
            f"checked 0: {ok3}; {time.time()-t0:.1f}s")
        out.append({"row": sym, "status": status, "M": cs.M, "Qp": cs.Qp, "kappa": kappa, "cusps": len(classes),
                    "zero_classes": " ".join(map(str, zr)), "n_lambda": nl, "bound": str(bound),
                    "n_coeffs_checked": nchk, "control_nonzero_found": nz_found})
    log(f"done: {sum(1 for o in out if o['status']=='OK')} OK, "
        f"{sum(1 for o in out if o['status']=='FAIL')} FAIL, "
        f"{sum(1 for o in out if o['status']=='not checked')} not checked; {time.time()-t00:.0f}s")
    keys = []
    for o in out:
        for k in o:
            if k not in keys:
                keys.append(k)
    with open(os.path.join(HERE, f"taskC_{args.tag}.csv"), "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=keys)
        wr.writeheader()
        for o in out:
            wr.writerow(o)


if __name__ == "__main__":
    main()
