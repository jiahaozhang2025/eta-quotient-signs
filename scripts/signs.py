"""Exact coefficients and sign patterns of the eta quotients in Table 1 of arXiv:2409.07164.

For a row 1^e1 2^e2 ... 5^e5, C(n) is the coefficient of q^n in prod_d (q^d;q^d)_inf^(e_d),
computed exactly (python-flint fmpz_poly, truncated products):
  (q^d;q^d)_inf      = pentagonal series in q^d,
  1/(q^d;q^d)_inf    = partition series in q^d.
s(n) = sign C(n).  For every row we find the header patterns (P, pattern) that s(n) obeys
for all 0 <= n <= N, and the shortest period of s on [0, N].

Inputs : ../data/rows_pdf_<tag>.txt, ../data/headers_pdf_<tag>.txt (parse_table.py), ../table_html.txt (v1 only)
Output : ../data/rows_<tag>_N.csv   (row, html_block, matched_patterns, min_period, pattern_from_data,
                               first violation of html_block if any)
Usage  : python -P signs.py N [v1|v2025]   (v1 also cross-checks the HTML block assignment)
"""
import csv
import sys
from pathlib import Path

import flint
from flint import fmpz_poly, fmpz_series

HERE = Path(__file__).resolve().parent.parent
DATA = HERE / "data"


def pentagonal(N, step=1):
    c = [0] * (N + 1)
    c[0] = 1
    k = 1
    while True:
        g1 = k * (3 * k - 1) // 2 * step
        g2 = k * (3 * k + 1) // 2 * step
        if g1 > N:
            break
        s = -1 if k % 2 else 1
        c[g1] += s
        if g2 <= N:
            c[g2] += s
        k += 1
    return c


class EtaCoeffs:
    def __init__(self, N):
        self.N = N
        flint.ctx.cap = N + 1
        inv = 1 / fmpz_series(pentagonal(N), prec=N + 1)
        assert inv.prec >= N + 1
        self.part = [int(inv[i]) for i in range(N + 1)]
        self.cache = {}

    def base(self, d, sign):
        """(q^d;q^d)^(+1) or ^(-1), truncated."""
        key = (d, sign)
        if key not in self.cache:
            if sign > 0:
                c = pentagonal(self.N, d)
            else:
                c = [0] * (self.N + 1)
                for i in range(0, self.N // d + 1):
                    c[i * d] = self.part[i]
            self.cache[key] = fmpz_poly(c)
        return self.cache[key]

    def power(self, d, e):
        key = ("pow", d, e)
        if key not in self.cache:
            b = self.base(d, 1 if e > 0 else -1)
            r = fmpz_poly([1])
            for _ in range(abs(e)):
                r = r.mul_low(b, self.N + 1)
            self.cache[key] = r
        return self.cache[key]

    def coeffs(self, row):
        r = fmpz_poly([1])
        for d, e in row:
            r = r.mul_low(self.power(d, e), self.N + 1)
        return [int(r[i]) for i in range(self.N + 1)]


def sgn(x):
    return (x > 0) - (x < 0)


def pat_str(signs):
    return "".join({1: "+", -1: "-", 0: "0"}[s] for s in signs)


def parse_row(s):
    row = []
    for t in s.split():
        b, e = t.split("^")
        row.append((int(b), int(e)))
    return tuple(row)


def read_html():
    blocks = {}
    cur = None
    for ln in (HERE / "table_html.txt").read_text().splitlines():
        ln = ln.strip()
        if not ln or ln.startswith("#"):
            continue
        if "/" in ln:
            P, pat = ln.split("/")
            assert len(pat) == int(P), ln
            cur = pat
            continue
        blocks[parse_row(ln)] = cur
    return blocks


def first_violation(signs, pat):
    P = len(pat)
    want = {"+": 1, "-": -1, "0": 0}
    for n, s in enumerate(signs):
        if s != want[pat[n % P]]:
            return n
    return None


def min_period(signs, maxP=60):
    for P in range(1, maxP + 1):
        if all(signs[n] == signs[n % P] for n in range(len(signs))):
            return P
    return None


def main():
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
    tag = sys.argv[2] if len(sys.argv) > 2 else "v1"
    pdf_rows = [parse_row(l) for l in (DATA / f"rows_pdf_{tag}.txt").read_text().splitlines() if l.strip()]
    pdf_pats = [l.strip() for l in (DATA / f"headers_pdf_{tag}.txt").read_text().splitlines() if l.strip()]
    html = read_html() if tag == "v1" else {}
    pats = sorted(set(pdf_pats) | set(html.values()), key=lambda p: (len(p), p))
    rows = list(dict.fromkeys(pdf_rows + list(html)))
    only_html = [r for r in html if r not in set(pdf_rows)]
    print(f"N={N}: {len(rows)} rows ({len(pdf_rows)} from PDF, {len(html)} from HTML, "
          f"{len(only_html)} only in HTML); {len(pats)} distinct header patterns")
    for r in only_html:
        print("  only in HTML:", " ".join(f"{b}^{e}" for b, e in r))
    E = EtaCoeffs(N)
    out = []
    for row in rows:
        c = E.coeffs(row)
        s = [sgn(x) for x in c]
        matched = [p for p in pats if first_violation(s, p) is None]
        P = min_period(s)
        hb = html.get(row, "")
        out.append({
            "row": " ".join(f"{b}^{e}" for b, e in row),
            "html_block": hb,
            "matched": ";".join(matched),
            "min_period": P if P else "",
            "data_pattern": pat_str(s[:P]) if P else "",
            "html_first_violation": (first_violation(s, hb) if hb else ""),
            "nonzero_at_N": sgn(c[N]),
        })
    path = DATA / f"rows_{tag}_{N}.csv"
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    nm = [o for o in out if not o["matched"]]
    bad_html = [o for o in out if o["html_block"] and o["html_first_violation"] not in ("", None)]
    print(f"rows matching some header pattern on [0,{N}]: {len(out) - len(nm)} / {len(out)}")
    print(f"rows whose HTML block is violated: {len(bad_html)}")
    for o in bad_html:
        print("  HTML-violated:", o["row"], "| block", o["html_block"], "| first n", o["html_first_violation"],
              "| matched", o["matched"] or "-", "| min period", o["min_period"])
    for o in nm:
        print("  no header matches:", o["row"], "| min period", o["min_period"], o["data_pattern"])
    used = {p for o in out for p in o["matched"].split(";") if p}
    print("header patterns with no row:", [p for p in pats if p not in used])
    print("wrote", path)


if __name__ == "__main__":
    main()
