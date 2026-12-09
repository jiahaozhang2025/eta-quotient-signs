import sys
sys.path.insert(0, r"C:\Data\math_handoff\etaquotients\scripts")
from certify import Row, A
from fractions import Fraction as Fr
rw = Row("1^-1 2^6 3^-2 4^-5 5^-2", K0=8)
for gi,(key,ts) in enumerate(rw.groups[:4]):
    print(gi, key, float(key)**0.5, [(t["k"], t["mu"]) for t in ts])
for r in (5,7,1,3,0,2):
    vals=[]
    for gi in range(3):
        ts=rw.groups[gi][1]
        lam=sum((rw.wf(t)*rw.K(t,r).real for t in ts))
        vals.append(lam)
    print(r, [v.mid().str(6) for v in vals], "ratio |L1/L0| =", (abs(vals[1])/abs(vals[0])).mid().str(5) if not vals[0].contains(0) else None)
