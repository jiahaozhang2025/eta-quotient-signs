"""For the row(s) where the literal reading of mu_min (end of Sec. 4: least principal mu over ALL principal j,
including those with c_j = 0) makes condition (iv) fail at the listed N0, find the least integer N0 for which
(i)-(iv) hold under that reading, leaf by leaf (bisection; each candidate is checked with the same code as
taskB_certificates.verify_row). Shows whether the row would still be certified with n0 <= 10000.
Usage: python taskB_literal_rescue.py "1^7 2^-7 3^-10 4^-2 5^3"
"""
import csv
import math
import os
import sys
from fractions import Fraction as Fr

from common import HERE, ROOT, low_priority
import taskB_certificates as TB


def leaf_ok(rowd, lf, N0):
    lf2 = dict(lf)
    lf2["N0"] = str(N0)
    res, lo = TB.verify_row((rowd, [lf2], None, "all", 200))
    L = lo[0]
    return L["i"] and L["ii"] and L["iii"] and L["iv"], L["Phi_over_ell"]


def main():
    low_priority()
    sym = sys.argv[1] if len(sys.argv) > 1 else "1^7 2^-7 3^-10 4^-2 5^3"
    cdir = os.path.join(ROOT, "repro", "certificates")
    rowd = next(r for r in csv.DictReader(open(os.path.join(cdir, "rows.csv"))) if r["row"] == sym)
    leaves = [s for s in csv.DictReader(open(os.path.join(cdir, "subclasses.csv"))) if s["row"] == sym]
    alpha = Fr(rowd["alpha"])
    out = open(os.path.join(HERE, "taskB_literal_rescue.log"), "w")
    n0 = 0
    for lf in leaves:
        lo = int(lf["N0"])
        ok, _ = leaf_ok(rowd, lf, lo)
        assert not ok or True
        hi = lo
        while not leaf_ok(rowd, lf, hi)[0]:
            hi *= 2
        lo_ = lo if not ok else lo  # lo fails (or is the listed value)
        if ok:
            best = lo
        else:
            a, b = lo, hi        # a fails, b passes
            while b - a > 1:
                m = (a + b) // 2
                if leaf_ok(rowd, lf, m)[0]:
                    b = m
                else:
                    a = m
            best = b
        ratio = leaf_ok(rowd, lf, best)[1]
        n0l = math.ceil(best - alpha)
        n0 = max(n0, n0l)
        line = (f"{sym} class {lf['residue']} leaf {lf['r2']} mod {lf['M']}: listed N0 {lf['N0']}; least N0 under the "
                f"literal mu_min reading = {best} (Phi/ell there {ratio}); n0 contribution {n0l}")
        print(line)
        out.write(line + "\n")
    line = f"row n0 under the literal reading: {n0} (listed n0 {rowd['n0']}); <= 10000: {n0 <= 10000}"
    print(line)
    out.write(line + "\n")


if __name__ == "__main__":
    main()
