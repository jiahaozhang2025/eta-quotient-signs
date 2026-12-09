import csv, re, collections
from fractions import Fraction
D = r"C:\Data\math_handoff\etaquotients\data"
W = r"C:\Data\math_handoff\etaquotients\writeup"

def rd(f):
    return list(csv.DictReader(open(D + "\\" + f)))

P = rd("predict_v2025.csv")
O = rd("open_v2025.csv")
CP = {r['row']: r for r in rd("certify_w_pos.csv")}
CN = {r['row']: r for r in rd("certify_w_neg_finite.csv")}
Z = {r['row']: r for r in rd("zero_proofs.csv")}
DT = {r['row']: r for r in rd("discover_table.csv")}
print("predict", len(P), "open", len(O), "CP", len(CP), "CN", len(CN), "Z", len(Z), "DT", len(DT))
print("predict==open rows/pattern/status:", all(a['row'] == b['row'] and a['pattern'] == b['pattern'] and a['status'] == b['status'] and a['period'] == b['period'] for a, b in zip(P, O)))
print("status counts", collections.Counter(r['status'] for r in P))
# coverage
rows = [r['row'] for r in P]
print("CP+CN cover all, disjoint:", set(CP) | set(CN) == set(rows), not (set(CP) & set(CN)))
for r in P:
    w = Fraction(r['weight'])
    if r['row'] in CP: assert w >= 0, r
    if r['row'] in CN: assert w < 0, r
# rows with 0 in pattern
zrows = [r for r in P if '0' in r['pattern']]
print("rows with 0 in pattern", len(zrows), collections.Counter(r['status'] for r in zrows))
print("zero_proofs rows == rows with 0:", set(Z) == set(r['row'] for r in zrows), "all PROVED:", all(z['verdict'] == 'PROVED' for z in Z.values()))
# zero residues check
for r in zrows:
    z = Z[r['row']]
    pat = r['pattern']
    want = [i for i, c in enumerate(pat) if c == '0']
    got = sorted(int(x) for x in z['zero_residues'].replace(';', ' ').replace('|', ' ').split())
    if want != got:
        print("zero residue mismatch", r['row'], pat, want, z['zero_residues'])
failed = [r for r in list(CP.values()) + list(CN.values()) if r['verdict'] != 'PROVED']
print("cert FAILED rows", [f['row'] for f in failed])
certified = [r for r in P if (CP.get(r['row']) or CN.get(r['row']))['verdict'] == 'PROVED']
print("certified", len(certified), collections.Counter(r['status'] for r in certified))
print("certified with 0:", sum(1 for r in certified if '0' in r['pattern']), collections.Counter(r['status'] for r in certified if '0' in r['pattern']))
n0s = [(int((CP.get(r['row']) or CN.get(r['row']))['n0']), r['row'], r['weight']) for r in certified]
print("max n0", max(n0s), "max n0 w<0", max(x for x in n0s if Fraction(x[2]) < 0))
print("exact_checked_to", collections.Counter((CP.get(r) or CN.get(r))['exact_checked_to'] for r in rows))
rs = collections.Counter((CP.get(r['row']) or CN.get(r['row']))['note'] for r in certified)
print("rs among certified", rs)

# parse latex tables
def parse_tex(fn):
    out = []
    for line in open(W + "\\" + fn, encoding="utf-8"):
        line = line.strip()
        m = re.match(r"^(\d+) & (.*)\\\\$", line)
        if not m: continue
        cells = [c.strip() for c in m.group(2).split(" & ")]
        out.append((int(m.group(1)), cells))
    return out

def tex_row(s):
    s = s.strip('$')
    toks = re.findall(r"(\d+)\^\{(-?\d+)\}", s)
    return " ".join(f"{d}^{e}" for d, e in toks)

def tex_frac(s):
    s = s.strip('$')
    m = re.match(r"(-?)\\tfrac\{(\d+)\}\{(\d+)\}", s)
    if m:
        return Fraction(int(m.group(2)), int(m.group(3))) * (-1 if m.group(1) else 1)
    return Fraction(s)

def tex_rs(s):
    s = s.strip('$')
    if s in ('--',): return None
    parts = re.findall(r"\\tfrac\{(\d+)\}\{(\d+)\}|(\d+)", s)
    vals = []
    for a, b, c in parts:
        vals.append(Fraction(int(a), int(b)) if a else Fraction(int(c)))
    return tuple(vals)

T1 = parse_tex("rows_table.tex")
T2 = parse_tex("jyz_table.tex")
print("tab rows", len(T1), "jyz", len(T2))
openrows = [r for r in P if r['status'] != 'proved (JYZ)']
jyzrows = [r for r in P if r['status'] == 'proved (JYZ)']
print("open", len(openrows), "jyz", len(jyzrows))
HOLO = {"1^4 2^4 3^-2", "1^5 2^2 3^-3", "1^2 2^1 3^-2 4^2"}
holo_n0 = {"1^4 2^4 3^-2": 29, "1^5 2^2 3^-3": 172, "1^2 2^1 3^-2 4^2": 141}
holo_rs = {"1^5 2^2 3^-3": (Fraction(1, 4), Fraction(1)), "1^2 2^1 3^-2 4^2": (Fraction(1, 8), Fraction(1, 2))}
def check(T, ref, name):
    bad = 0
    meth = collections.Counter()
    for (i, cells), r in zip(T, ref):
        row = tex_row(cells[0])
        Pp = cells[1]; pat = cells[2].replace("\\texttt{", "").rstrip("}"); w = tex_frac(cells[3]); m = cells[4]; rs = tex_rs(cells[5]); n0 = cells[6]
        meth[m] += 1
        errs = []
        if row != r['row']: errs.append(("row", row, r['row']))
        if int(Pp) != int(r['period']): errs.append(("P", Pp, r['period']))
        if pat != r['pattern']: errs.append(("pat", pat, r['pattern']))
        if w != Fraction(r['weight']): errs.append(("w", w, r['weight']))
        c = CP.get(r['row']) or CN.get(r['row'])
        if r['row'] in HOLO:
            exp_m = 'H'; exp_n0 = str(holo_n0[r['row']]); exp_rs = holo_rs.get(r['row'])
        elif c['verdict'] != 'PROVED':
            exp_m = '--'; exp_n0 = '--'; exp_rs = None
        else:
            exp_m = ('P' if Fraction(r['weight']) >= 0 else 'N') + ('+Z' if '0' in r['pattern'] else '')
            exp_n0 = c['n0']
            mm = re.match(r"r=(\S+) s=(\S+)", c['note'])
            exp_rs = (Fraction(mm.group(1)), Fraction(mm.group(2)))
        if m != exp_m: errs.append(("method", m, exp_m))
        if n0 != exp_n0: errs.append(("n0", n0, exp_n0))
        if rs != exp_rs: errs.append(("rs", rs, exp_rs))
        if errs:
            bad += 1
            print(name, i, r['row'], errs)
    print(name, "checked", len(T), "bad", bad, "methods", meth)
check(T1, openrows, "rows")
check(T2, jyzrows, "jyz")
# earlier-proof column
for T, nm in ((T1, 'rows'), (T2, 'jyz')):
    for i, cells in T:
        if cells[7]:
            print(nm, i, tex_row(cells[0]), cells[7])

# Prop discover (a)
def same(p1, p2):
    import math
    L = len(p1) * len(p2) // math.gcd(len(p1), len(p2))
    return p1 * (L // len(p1)) == p2 * (L // len(p2))
ok = 0
for r in P:
    d = DT[r['row']]
    if d['status'] in ('purely periodic', 'eventually periodic', 'eventual (n1 beyond exact range)') and d['pattern'] == r['pattern'] and int(d['period']) == int(r['period']):
        ok += 1
        if d['status'] != 'purely periodic':
            print("discover found pattern but not purely periodic:", r['row'], d['status'], d['n1'], d['last_violation'])
    else:
        print("discover differs", r['row'], r['pattern'], d['status'], d['pattern'], d['n1'])
print("discover exact matches", ok)
print("discover statuses (A.1)", collections.Counter(DT[r['row']]['status'] for r in P))
print("max discover n1 for A.1 proved", max(int(DT[r['row']]['n1']) for r in P if DT[r['row']]['status'] == 'purely periodic'))
print("rs in discover", collections.Counter(DT[r]['rs'] for r in DT))
