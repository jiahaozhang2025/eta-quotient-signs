"""Reviewer: independent cusp count for Gamma0(M) cap Gamma1(Q) via orbits on +-(x, y) mod M (cusps of Gamma(M)),
under the image {(a b; 0 d) : d = 1 mod Q}; and check that zero_proof.Group's representatives hit every orbit once."""
import sys
from math import gcd
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
from zero_proof import Group  # noqa: E402


def orbits(M, Q):
    vecs = [(x, y) for x in range(M) for y in range(M) if gcd(gcd(x, y), M) == 1]
    idx = {v: i for i, v in enumerate(vecs)}
    parent = list(range(len(vecs)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    def union(i, j):
        a, b = find(i), find(j)
        if a != b:
            parent[a] = b

    allu = [d for d in range(1, M) if gcd(d, M) == 1 and (d - 1) % Q == 0]
    units, span = [], {1}
    for d in allu:
        if d in span:
            continue
        units.append(d)
        frontier = list(span)
        while frontier:
            new = []
            for s0 in frontier:
                for g in units:
                    t = s0 * g % M
                    if t not in span:
                        span.add(t)
                        new.append(t)
            frontier = new
    assert span == set(allu)
    for (x, y), i in idx.items():
        union(i, idx[((x + y) % M, y)])          # (1 1; 0 1)
        union(i, idx[((-x) % M, (-y) % M)])      # -I (cusps are +- classes)
        for d in units:
            a = pow(d, -1, M)
            union(i, idx[((a * x) % M, (d * y) % M)])
    roots = {}
    for v, i in idx.items():
        roots.setdefault(find(i), []).append(v)
    return roots, idx, find


for M, Q in ((864, 6), (576, 24)):
    roots, idx, find = orbits(M, Q)
    G = Group(M, Q).enumerate()
    hit = {}
    for a, c in G.cusps:
        if c == 0:
            a = 1
        r = find(idx[(a % M, c % M)])
        hit[r] = hit.get(r, 0) + 1
    print(f"Gamma0({M}) cap Gamma1({Q}): independent orbit count {len(roots)}; Group.cusps {len(G.cusps)}; "
          f"orbits hit {len(hit)}; max hits per orbit {max(hit.values())}")
