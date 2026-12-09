"""Discovery mode: certify the eventual sign pattern of an eta quotient WITHOUT being told a period.

The refinement procedure of Sec. 5.2 of the paper is started with P = 1 (a single class, all n), with K0 = 60.
For each leaf of the refinement:
  * leaf with a main group: Theorem 5.5 / Lemma 5.? (threshold) gives N0, computed by the programs of
    Computation comp:cert (certify_pos.RowPos for w >= 0, certify_neg_finite.RowNeg for w < 0), trying the same grid
    of (r, s) as batch_certify_neg_finite.py when the default (1/4, 1) gives no threshold;
  * leaf without a main group: the leaves are first merged into the coarsest classes covered by such leaves; for each
    merged class n = r (mod P) the series G_r of Sec. 6 is tested exactly for holomorphy at every cusp (principal
    parts C_lambda, eq. (Clambda); zero_proof.pp_zero_at) on a group Gamma0(M) cap Gamma1(Q) on which the translates
    share the multiplier (zero_proof.chi_trivial), together with the coefficients of exponent n + alpha < 0 (cusp
    infinity).  Outcome:  Z = G_r == 0 (Prop. prop:zero: also the coefficients with n + alpha <= max(0, w kappa/12)
    vanish),  H = holomorphic at every cusp but not proved zero (polynomial growth, Prop. prop:subexp),
    U = some principal part is nonzero, or no suitable group within the index cap (unresolved).
The leaves are combined into the pattern modulo M* = lcm of the leaf moduli, which is reduced to its least period p.
Then a(n) is computed exactly (signs.EtaCoeffs, fmpz) for n <= min(n1, NEXACT), n1 = max over leaves of
ceil(N0 - alpha), and the last n at which sgn a(n) differs from the pattern (on classes + - 0) is recorded.
If n1 <= NEXACT and there is no violation, sgn a(n) follows the pattern for ALL n >= 0 on those classes.

Usage:  python -P discover.py "1^-1 2^6 3^-2 4^-5 5^-2"
"""
import sys
import time
from fractions import Fraction as Fr
from math import gcd, lcm
from pathlib import Path

from flint import arb

sys.path.insert(0, str(Path(__file__).resolve().parent))
import zero_proof as zp  # noqa: E402
from certify import A  # noqa: E402
from certify_neg_finite import RowNeg  # noqa: E402
from certify_pos import RowPos  # noqa: E402
from signs import EtaCoeffs  # noqa: E402

K0 = 60
GRID = [(Fr(1, 4), Fr(1)), (Fr(1, 8), Fr(1, 2)), (Fr(1, 2), Fr(2)), (Fr(1, 8), Fr(2)), (Fr(1, 2), Fr(1, 2)),
        (Fr(1, 2), Fr(4))]
CAP_MOD = 720           # a node whose refinement would need a larger modulus is not refined further: it becomes a
                        # leaf without main group ("cut"), which the holomorphy test below then decides or leaves U
CAP_LEAVES = 2000       # largest number of leaves
CAP_INDEX = 200000      # largest index [SL2(Z):Gamma'] for the holomorphy test
NEXACT = 30000          # exact coefficients are computed up to min(n1, NEXACT) (at least NMIN)
NMIN = 2000


class TooFine(Exception):
    pass


def make_row(s, r=Fr(1, 4), sp=Fr(1)):
    w = Fr(sum(e for _, e in zp.parse_row(s)), 2)
    return (RowPos if w >= 0 else RowNeg)(s, K0, r, sp)


def refine(rw):
    """The procedure Refine(1, 0, 1) of Sec. 5.2 (same steps as certify.Row.subclasses), with caps."""
    out = []

    # groups of rate <= eps0 = sqrt(mu*)/(K0+1) cannot be main groups ((H3) fails): a class on which all faster groups
    # vanish is a leaf without main group, i.e. case (b) of Theorem thm:dichotomy with eps = eps0
    floor = Fr(rw.mu_max) / (K0 + 1) ** 2

    def decide(M, r0, gi):
        if len(out) > CAP_LEAVES:
            raise TooFine(f"more than {CAP_LEAVES} leaves")
        if gi == len(rw.groups) or rw.groups[gi][0] <= floor:
            out.append((M, r0, None, arb(0)))
            return
        ts = [t for t in rw.groups[gi][1] if not rw.vanishes_on(t, M, r0)]
        if not ts:
            decide(M, r0, gi + 1)
            return
        M2 = lcm(M, *[t["k"] for t in ts])
        if M2 > CAP_MOD:
            out.append((M, r0, None, arb(0)))  # cut
            return
        for r2 in range(r0, M2, M):
            lam = sum((rw.wf(t) * rw.K(t, r2).real for t in ts), arb(0))
            if lam > 0 or lam < 0:
                out.append((M2, r2, gi, lam))
            elif rw.group_zero(ts, r2):
                decide(M2, r2, gi + 1)
            else:
                raise RuntimeError(f"undecided combined main term at {r2} mod {M2}")

    decide(1, 0, 0)
    return out


def leaf_threshold(rw, M, r2, gi, lam):
    """N0 for one leaf with main group (as in certify_pos.certify_pos), or None."""
    R = A(rw.groups[gi][0]).sqrt()
    terms = rw.f_terms(M, r2, gi, lam)  # raises RuntimeError if (H3) fails
    ks = sorted({t["k"] for t in rw.groups[gi][1]})
    kreq = max(ks)
    for gj in range(gi):
        for t in rw.groups[gj][1]:
            if not rw.vanishes_on(t, M, r2):
                kreq = max(kreq, t["k"])
    return rw.N0_for(terms, R, kmain=kreq)


def coarse_classes(leaves, Mstar):
    """Coarsest classes (d, r mod d), d | M*, each a union of leaves without main group, covering all such leaves."""
    kind = [None] * Mstar
    for M, r2, gi, _ in leaves:
        for x in range(r2, Mstar, M):
            kind[x] = gi
    divs = [d for d in range(1, Mstar + 1) if Mstar % d == 0]
    chosen = []
    covered = [False] * Mstar
    for x in range(Mstar):
        if kind[x] is not None or covered[x]:
            continue
        for d in divs:
            if all(kind[y] is None for y in range(x % d, Mstar, d)):
                chosen.append((d, x % d))
                for y in range(x % d, Mstar, d):
                    covered[y] = True
                break
    return chosen


def holo_test(s, P, r, alpha, w):
    """Classify the class n = r (mod P): 'Z', 'H' or 'U' (see the module docstring), with a note."""
    row = zp.parse_row(s)
    w2 = int(2 * w)
    L = 1
    for d, _ in row:
        L = lcm(L, d)
    grp = None
    for idx, M, Q in zp.candidate_groups(L, P):
        if idx > CAP_INDEX:
            break
        G = zp.Group(M, Q).enumerate()
        # the checks of step 1 of Computation comp:zero, as in zero_proof.prove
        if len(G.order) != idx:
            raise RuntimeError(f"coset count {len(G.order)} != index {idx}")
        if not all(G.contains(g) for g in G.gens):
            raise RuntimeError("a Schreier generator is not in Gamma'")
        ok, _ = zp.chi_trivial(row, P, G.gens)
        if ok:
            grp = G
            break
    if grp is None:
        return "U", "no group with trivial chi_j within the index cap"
    cache = {}
    for a, c in grp.cusps:
        if c == 0:
            continue
        ok, lam = zp.pp_zero_at(row, w2, P, r, a, c, cache)
        if not ok:
            return "U", f"principal part at cusp {a}/{c} nonzero (lambda={lam})"
    kappa = len(grp.order)
    bound = max(Fr(0), w * kappa / 12)
    nmax = max(int(bound - alpha) + 1, 1)
    co = EtaCoeffs(max(nmax, 10)).coeffs(row)
    neg = [n for n in range(r, min(nmax, len(co) - 1) + 1, P) if n + alpha < 0 and co[n] != 0]
    if neg:
        return "U", f"coefficient a({neg[0]}) of negative exponent is nonzero"
    small = [n for n in range(r, nmax + 1, P) if n + alpha <= bound and co[n] != 0]
    if not small:
        return "Z", f"G_r == 0 (Gamma0({grp.M}) cap Gamma1({grp.Q}), index {kappa})"
    return "H", f"holomorphic at all {len(grp.cusps)} cusps, a({small[0]}) != 0"


def least_period(pat):
    n = len(pat)
    for p in range(1, n + 1):
        if n % p == 0 and all(pat[i] == pat[i % p] for i in range(n)):
            return p
    return n


def discover(s, verbose=False):
    t0 = time.time()
    row = zp.parse_row(s)
    w = Fr(sum(e for _, e in row), 2)
    alpha = Fr(sum(d * e for d, e in row), 24)
    res = {"row": s, "weight": str(w), "alpha": str(alpha)}
    if not any(zp.principal_terms(row, g) for g in range(1, 61) if 60 % g == 0):
        # no principal term at any cusp (principal values depend on k only through gcd(k, L), L | 60)
        k, note = holo_test(s, 1, 0, alpha, w)
        res.update(leaves=1, Mstar=1, period=1, pattern=k if k != "Z" else "0", n1=0, rs="", classes=f"{k}:1",
                   exact_to="", first_violation="", last_violation="", status="no principal terms",
                   note=note, seconds=round(time.time() - t0, 1))
        return res
    rw = make_row(s)
    try:
        leaves = refine(rw)
    except TooFine as ex:
        res.update(status="too fine", note=str(ex), seconds=round(time.time() - t0, 1))
        if verbose:
            print(res)
        return res
    Mstar = 1
    for M, _, _, _ in leaves:
        Mstar = lcm(Mstar, M)
    res["leaves"] = len(leaves)
    res["Mstar"] = Mstar
    # thresholds
    n1 = 0
    rs_used = set()
    notes = []
    sign_of = {}
    bad = 0
    for M, r2, gi, lam in leaves:
        if gi is None:
            continue
        sign_of[(M, r2)] = "+" if lam > 0 else "-"
        N0 = None
        for rr, ss in GRID:
            row_rs = rw if (rr, ss) == (rw.r, rw.sp) else make_row(s, rr, ss)
            try:
                N0 = leaf_threshold(row_rs, M, r2, gi, lam)
            except RuntimeError as ex:
                notes.append(f"{r2} mod {M}: {str(ex)[:60]}")
                N0 = None
                break  # (H3) failure does not depend on (r, s)
            if N0 is not None:
                rs_used.add(f"{rr},{ss}")
                break
        if N0 is None:
            bad += 1
            sign_of[(M, r2)] = "?"
            continue
        n1 = max(n1, int(-(-(Fr(N0) - alpha) // 1)))
    # classes without main group
    holo = {}
    for d, r in coarse_classes(leaves, Mstar):
        k, note = holo_test(s, d, r, alpha, w)
        holo[(d, r)] = k
        if k != "Z":
            notes.append(f"{r} mod {d}: {k} ({note})")
    # pattern modulo M*
    pat = [None] * Mstar
    for M, r2, gi, lam in leaves:
        if gi is not None:
            for x in range(r2, Mstar, M):
                pat[x] = sign_of[(M, r2)]
    for (d, r), k in holo.items():
        for x in range(r, Mstar, d):
            pat[x] = "0" if k == "Z" else k
    assert all(c is not None for c in pat)
    p = least_period(pat)
    pattern = "".join(pat[:p])
    res.update(period=p, pattern=pattern if p <= 120 else f"(length {p})",
               n1=n1, rs=";".join(sorted(rs_used)))
    counts = {c: pattern.count(c) for c in "+-0HU?"}
    res["classes"] = " ".join(f"{c}:{v}" for c, v in counts.items() if v)
    # exact coefficients
    Nx = min(max(n1, NMIN), NEXACT)
    co = EtaCoeffs(Nx).coeffs(zp.parse_row(s))
    last = -1
    first = None
    for n in range(Nx + 1):
        c = pattern[n % p]
        if c in "+-0":
            sg = "+" if co[n] > 0 else "-" if co[n] < 0 else "0"
            if sg != c:
                last = n
                if first is None:
                    first = n
    res["exact_to"] = Nx
    res["first_violation"] = "" if first is None else first
    res["last_violation"] = "" if last < 0 else last
    resolved = counts.get("H", 0) == 0 and counts.get("U", 0) == 0 and counts.get("?", 0) == 0
    if not resolved:
        status = "partial"
    elif n1 > NEXACT:
        status = "eventual (n1 beyond exact range)"
    elif last < 0:
        status = "purely periodic"
    else:
        status = "eventually periodic"
    res["status"] = status
    res["note"] = " | ".join(notes)[:300]
    res["seconds"] = round(time.time() - t0, 1)
    if verbose:
        for M, r2, gi, lam in leaves:
            print(f"  leaf {r2} mod {M}: " + ("no main group" if gi is None else
                  f"group {gi} rate^2={rw.groups[gi][0]} k={sorted({t['k'] for t in rw.groups[gi][1]})} "
                  f"Lambda={lam.mid().str(6)}"))
        for k, v in res.items():
            print(f"  {k}: {v}")
    return res


if __name__ == "__main__":
    out = discover(sys.argv[1], verbose=True)
    if "period" not in out or out.get("status") == "no principal terms":
        print(out)
