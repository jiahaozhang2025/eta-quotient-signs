import sys
sys.path.insert(0, r"C:\Data\math_handoff\etaquotients\scripts")
from certify import Row
for s,pat in [("1^-1 2^4 3^-3 4^1","++-"),("1^4 3^-3","+-+"),("1^3 2^-2 3^-3","+-+")]:
    rw = Row(s, K0=12)
    print(s, "fastest groups:", [(float(k)**0.5, [t["k"] for t in ts]) for k,ts in rw.groups[:3]])
    for r in range(len(pat)):
        for M,r2,gi,lam in rw.subclasses(len(pat), r):
            print("   class",r2,"mod",M,"main group index",gi,"k's",[t["k"] for t in rw.groups[gi][1]],"Lambda",lam.mid().str(5))
