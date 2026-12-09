import csv, itertools, math, collections, re, sys
from fractions import Fraction
D = r"C:\Data\math_handoff\etaquotients\data"

def parse(row):
    e = [0]*6
    for t in row.split():
        d, x = t.split('^')
        e[int(d)] = int(x)
    return tuple(e[1:])

def key(e):
    return tuple(e)

# 1. box count
box = []
for e in itertools.product(range(-8, 9), repeat=5):
    s = sum(abs(x) for x in e)
    if 1 <= s <= 8:
        ds = [d+1 for d in range(5) if e[d] != 0]
        g = 0
        for d in ds: g = math.gcd(g, d)
        box.append((e, g))
print("box all (1<=sum|e|<=8):", len(box), " gcd=1:", sum(1 for e, g in box if g == 1))
boxset = set(e for e, g in box if g == 1)

C = list(csv.DictReader(open(D + r"\census_S8.csv")))
print("census rows", len(C))
cset = [parse(r['row']) for r in C]
print("distinct", len(set(cset)), "equal to box:", set(cset) == boxset)

# weight / alpha consistency
bad = 0
for r, e in zip(C, cset):
    w = Fraction(sum(e), 2)
    a = Fraction(sum((d+1)*e[d] for d in range(5)), 24)
    if Fraction(r['weight']) != w or Fraction(r['alpha']) != a:
        bad += 1
print("weight/alpha mismatches", bad)

st = collections.Counter(r['status'] for r in C)
print(st)

def classes_of(r):
    out = {}
    for t in r['classes'].split():
        k, v = t.rsplit(':', 1)
        out[k] = int(v)
    return out

proved_status = {'purely periodic', 'eventually periodic', 'eventual (n1 beyond exact range)'}
proved = [r for r in C if r['status'] in proved_status]
print("proved", len(proved))
# check no H/U/? in proved
for r in proved:
    pat = r['pattern']
    if any(ch in pat for ch in 'HU?'):
        print("proved with HUP", r['row'], pat)
    cl = classes_of(r)
    if any(k in cl for k in ('H', 'U', '?')):
        print("proved with HU class", r['row'], cl)
# partial split
partial = [r for r in C if r['status'] == 'partial']
hU = collections.Counter()
for r in partial:
    pat = r['pattern']
    hU[('H' in pat, 'U' in pat, '?' in pat)] += 1
print("partial: (H,U,?) counts", hU)
nopr = [r for r in C if r['status'] == 'no principal terms']
print("no principal patterns", collections.Counter(r['pattern'] for r in nopr))
# n1 checks
for r in C:
    if r['status'] == 'purely periodic':
        assert int(r['n1']) <= 30000, r
        assert int(r['exact_to']) >= int(r['n1']), r
        assert r['last_violation'] == '' and r['first_violation'] == '', r
    if r['status'] == 'eventually periodic':
        assert int(r['n1']) <= 30000, r
        assert int(r['exact_to']) >= int(r['n1']), r
        assert r['last_violation'] != '', r
    if r['status'] == 'eventual (n1 beyond exact range)':
        assert int(r['n1']) > 30000, r
        assert int(r['exact_to']) == 30000, r
print("n1/exact_to consistency OK")
print("exact_to values among proved:", collections.Counter(int(r['exact_to']) >= max(2000, min(int(r['n1']), 30000)) for r in proved))

# weights
byw = collections.defaultdict(lambda: [0, 0])
for r in C:
    byw[Fraction(r['weight'])][0] += 1
    if r['status'] in proved_status: byw[Fraction(r['weight'])][1] += 1
for w in sorted(byw): print("w", w, byw[w])
print("w<=0 total", sum(v[0] for w, v in byw.items() if w <= 0), "proved", sum(v[1] for w, v in byw.items() if w <= 0))
for r in C:
    if Fraction(r['weight']) >= Fraction(7, 2):
        e = parse(r['row'])
        assert min(e) >= 0
        assert r['status'] == 'no principal terms', (r['row'], r['status'])
print("w>=7/2: all nonneg and all 'no principal terms'")

# least period of the pattern
def least_period(p):
    n = len(p)
    for q in range(1, n+1):
        if n % q == 0 and p == p[:q]*(n//q):
            return q
    return n
per = collections.Counter()
for r in proved:
    p = r['pattern']
    if p.startswith("("): per[int(r["period"])] += 1; continue
    assert len(p) == int(r["period"]), r
    assert least_period(p) == len(p), r
    per[len(p)] += 1
print("periods", sorted(per.items()))
print("with 0:", sum(1 for r in proved if '0' in r['pattern']))
print("max Mstar (all)", max(int(r['Mstar']) for r in C), " (proved)", max(int(r['Mstar']) for r in proved))
m = max(proved, key=lambda r: int(r['n1']))
print("max n1 proved", m['row'], m['n1'], m['period'])
m2 = max(C, key=lambda r: int(r['n1']) if r['n1'] else -1)
print("max n1 all", m2['row'], m2['n1'], m2['status'])
print("Mstar argmax", [(r['row'], r['status']) for r in C if int(r['Mstar']) == max(int(x['Mstar']) for x in C)])

# tables
P = list(csv.DictReader(open(D + r"\predict_v2025.csv")))
V = list(csv.DictReader(open(D + r"\v1_removed.csv")))
print("A.1 rows", len(P), "v1 rows", len(V))
Pmap = {parse(r['row']): r for r in P}
Vmap = {parse(r['row']): r for r in V}
print("distinct A.1", len(Pmap), "distinct v1", len(Vmap), "overlap", len(set(Pmap) & set(Vmap)))
Cmap = {parse(r['row']): r for r in C}

def expand(p, L):
    return (p * (L // len(p)))
def same(p1, p2):
    L = len(p1) * len(p2) // math.gcd(len(p1), len(p2))
    return expand(p1, L) == expand(p2, L)

inA = [e for e in Pmap if e in Cmap]
inV = [e for e in Vmap if e in Cmap]
print("A.1 in census", len(inA), "v1 in census", len(inV))
# also: A.1 rows in the box but excluded (gcd>1)? sum|e|<=8 with gcd > 1
for nm, M in (("A1", Pmap), ("v1", Vmap)):
    for e in M:
        s = sum(abs(x) for x in e)
        if 1 <= s <= 8 and e not in Cmap:
            print(nm, "row with sum<=8 not in census (gcd>1?)", M[e]['row'])
okA = 0
for e in inA:
    c = Cmap[e]; lp = Pmap[e]['pattern']
    if c['status'] in proved_status and same(c['pattern'], lp):
        okA += 1
    else:
        print("A.1 mismatch", Pmap[e]['row'], lp, c['status'], c['pattern'])
print("A.1 found=listed", okA)
for e in inV:
    c = Cmap[e]; lp = Vmap[e]['v1_pattern']
    print("v1 in census", Vmap[e]['row'], "listed", lp, "found", c['pattern'], c['status'], 'same' if same(c['pattern'], lp) else 'DIFF')

pp2 = [r for r in C if r['status'] == 'purely periodic' and int(r['period']) >= 2]
print("purely periodic period>=2:", len(pp2))
intab = [r for r in pp2 if parse(r['row']) in Pmap or parse(r['row']) in Vmap]
print("of these in tables", len(intab))
pp1 = [r for r in C if r['status'] == 'purely periodic' and int(r['period']) == 1]
print("purely periodic period 1:", len(pp1), "in tables:", sum(1 for r in pp1 if parse(r['row']) in Pmap or parse(r['row']) in Vmap))
other = [r for r in pp2 if not (parse(r['row']) in Pmap or parse(r['row']) in Vmap)]
print("other", len(other), sorted(collections.Counter(int(r['period']) for r in other).items()))
# patterns of A.1 (headers)
Apats = []
for r in P:
    p = r['pattern']
    if not any(same(p, q) for q in Apats):
        Apats.append(p)
print("distinct A.1 patterns (up to period expansion):", len(Apats), " raw distinct strings", len(set(r['pattern'] for r in P)))
inpat = [r for r in other if any(same(r['pattern'], q) for q in Apats)]
outpat = [r for r in other if not any(same(r['pattern'], q) for q in Apats)]
print("other with A.1 pattern", len(inpat), "without", len(outpat))
newpats = []
for r in outpat:
    if not any(same(r['pattern'], q) for q in newpats):
        newpats.append(r['pattern'])
print("number of distinct new patterns", len(newpats))
# also check v1 patterns among them
Vpats = [r['v1_pattern'] for r in V]
print("outpat with a v1 pattern", sum(1 for r in outpat if any(same(r['pattern'], q) for q in Vpats)))
U = list(csv.DictReader(open(D + r"\census_S8_unlisted_periodic.csv")))
print("unlisted file rows", len(U), "set equal to 'other':", set(r['row'] for r in U) == set(r['row'] for r in other))
for ex in ["1^1 5^-2", "1^1 2^1 3^-3 4^3", "1^5 5^-3", "1^1 2^3 3^-1 4^-2 5^-1", "1^1 2^-2"]:
    r = Cmap[parse(ex)]
    print("example", ex, r['status'], r['period'], r['pattern'], 'n1=', r['n1'], 'in unlisted file:', ex in set(x['row'] for x in U),
          'A.1 pattern?', any(same(r['pattern'], q) for q in Apats))
# late starts
ev = [r for r in C if r['status'] == 'eventually periodic']
ev.sort(key=lambda r: -int(r['last_violation']))
for r in ev[:4]:
    print("late", r['row'], r['pattern'], r['last_violation'], r['n1'])
ev23 = [r for r in C if r['status'] == 'eventual (n1 beyond exact range)']
print("23 group max last violation", max(int(r['last_violation']) if r['last_violation'] else -1 for r in ev23))
# U quotients
for r in partial:
    if 'U' in r['pattern']:
        e = parse(r['row'])
        print("U:", r['row'], 'e5=', e[4], r['period'], r['pattern'], '|', r['note'][:300])
# too fine?
print("too fine:", sum(1 for r in C if 'fine' in r['status'] or 'fine' in r['note']))
print("rs values:", collections.Counter(r['rs'] for r in C))
