"""Referee scratch (round 8): rerun discover.discover on a slice of the 468 table rows in ONE process, with
instrumentation, and compare with the recorded data/discover_table.csv.  Writes nothing outside review_round8/.

Instrumentation:
  * cut leaves (refinement stopped by CAP_MOD) are counted (refine is replaced by a copy with a counter; its output
    is compared with the original refine on the same Row object);
  * zero_proof.Group.enumerate is wrapped: coset count == index_gamma(M, Q) and every Schreier generator in Gamma'
    (the checks of zero_proof.prove that discover.holo_test omits);
  * coarse_classes output is checked: every chosen class consists of no-main-group residues mod M*, and together they
    cover all of them.
Usage: python -X utf8 -P rerun_discover.py START STOP   (indices into the 468 rows, in csv order)
"""
import csv
import ctypes
import sys
import time
from math import lcm
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "scripts"))

if sys.platform == "win32":
    k = ctypes.windll.kernel32
    k.GetCurrentProcess.restype = ctypes.c_void_p
    k.SetPriorityClass.argtypes = [ctypes.c_void_p, ctypes.c_uint32]
    k.SetPriorityClass(k.GetCurrentProcess(), 0x40)

import discover as D  # noqa: E402
import zero_proof as zp  # noqa: E402
from flint import arb  # noqa: E402

STATS = {}

_orig_enum = zp.Group.enumerate


def checked_enum(self):
    out = _orig_enum(self)
    idx = zp.index_gamma(self.M, self.Q)
    assert len(self.order) == idx, ("coset count", self.M, self.Q, len(self.order), idx)
    assert all(self.contains(g) for g in self.gens), ("generator not in Gamma'", self.M, self.Q)
    STATS.setdefault("groups", set()).add((self.M, self.Q, idx))
    return out


zp.Group.enumerate = checked_enum

_orig_refine = D.refine


def counting_refine(rw):
    out = []
    cuts = []
    floor = D.Fr(rw.mu_max) / (D.K0 + 1) ** 2

    def decide(M, r0, gi):
        if len(out) > D.CAP_LEAVES:
            raise D.TooFine("cap")
        if gi == len(rw.groups) or rw.groups[gi][0] <= floor:
            out.append((M, r0, None, arb(0)))
            return
        ts = [t for t in rw.groups[gi][1] if not rw.vanishes_on(t, M, r0)]
        if not ts:
            decide(M, r0, gi + 1)
            return
        M2 = lcm(M, *[t["k"] for t in ts])
        if M2 > D.CAP_MOD:
            cuts.append((M, r0, gi, M2))
            out.append((M, r0, None, arb(0)))
            return
        for r2 in range(r0, M2, M):
            lam = sum((rw.wf(t) * rw.K(t, r2).real for t in ts), arb(0))
            if lam > 0 or lam < 0:
                out.append((M2, r2, gi, lam))
            elif rw.group_zero(ts, r2):
                decide(M2, r2, gi + 1)
            else:
                raise RuntimeError("undecided")

    decide(1, 0, 0)
    ref = _orig_refine(rw)
    assert [(a, b, c) for a, b, c, _ in ref] == [(a, b, c) for a, b, c, _ in out], "refine copy differs"
    STATS["cuts"] = cuts
    STATS["nomain"] = sum(1 for x in out if x[2] is None)
    STATS["floor_hit"] = any(gi < len(rw.groups) for gi in [None] if False)
    # (H3) for every main group: rate^2 > mu*/(K0+1)^2
    for M, r2, gi, lam in out:
        if gi is not None:
            assert rw.groups[gi][0] > floor
    return out


D.refine = counting_refine

_orig_coarse = D.coarse_classes


def checked_coarse(leaves, Mstar):
    ch = _orig_coarse(leaves, Mstar)
    none = set()
    for M, r2, gi, _ in leaves:
        if gi is None:
            none.update(range(r2, Mstar, M))
    cov = set()
    for d, r in ch:
        cls = set(range(r, Mstar, d))
        assert cls <= none, "merged class contains a main-group residue"
        cov |= cls
    assert cov == none, "merged classes do not cover"
    STATS["merged"] = ch
    return ch


D.coarse_classes = checked_coarse

FIELDS = ["status", "period", "pattern", "classes", "leaves", "Mstar", "n1", "rs", "exact_to", "first_violation",
          "last_violation"]


def main():
    a, b = int(sys.argv[1]), int(sys.argv[2])
    rec = list(csv.DictReader(open(ROOT / "data" / "discover_table.csv", encoding="utf-8")))[a:b]
    log = open(HERE / f"rerun_{a}_{b}.log", "w", encoding="utf-8")
    t0 = time.time()
    nbad = 0
    for r in rec:
        STATS.clear()
        res = D.discover(r["row"])
        diffs = [f for f in FIELDS if str(res.get(f, "")) != r[f]]
        if diffs:
            nbad += 1
        line = (f"{r['row']:30s} {res.get('status')!s:34s} p={res.get('period')} pat={res.get('pattern')} "
                f"n1={res.get('n1')} last={res.get('last_violation')} cuts={len(STATS.get('cuts', []))} "
                f"nomain={STATS.get('nomain')} merged={STATS.get('merged')} "
                f"groups={sorted(STATS.get('groups', []))} DIFF={diffs}")
        print(line, file=log, flush=True)
        if STATS.get("cuts"):
            print("   CUTS:", STATS["cuts"], file=log, flush=True)
    print(f"done {len(rec)} rows, {nbad} differ from the csv, {time.time() - t0:.0f}s", file=log, flush=True)


if __name__ == "__main__":
    main()
