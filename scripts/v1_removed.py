"""The 21 rows of Table 1 of arXiv:2409.07164v1 that are not in Table A.1 of the journal version (Remark rem:v1).

For each row, the header (period/pattern) under which v1 prints it was read off the rendered v1 PDF (pages 19-23; all 21
checked by eye on 300 dpi renderings, 2026-12-07). For the 13 rows that the HTML transcription ../table_html.txt covers,
the HTML header is the same; the script asserts this.

For each row:
  1. exact a(n), 0 <= n <= NMAX, two ways: signs.EtaCoeffs (fmpz_poly) and review_neg_finite/exact_crt.exact
     (nmod_poly over 18 primes + CRT); they must agree;
  2. the first n <= NMAX with sgn a(n) != pattern[n mod P], if any;
  3. if there is none: the certificate of Theorem thm:cert (certify_pos for w >= 0, certify_neg_finite for w < 0, same
     (r, s) grid as the batch drivers) and, if the pattern has a 0, zero_proof.prove. The row is PROVED if both succeed
     and n0 <= NMAX + 1.
  4. phase 2, for a row in ASYM (no violation <= NMAX, certificate CONFLICT): certify the pattern of the main terms,
     extend the exact range to its n0 + lcm(periods), and report the first violation of the v1 pattern.
Writes ../data/v1_removed.csv; the log is the standard output (saved as ../data/v1_removed.log).
Usage: python -P v1_removed.py [NMAX]   (default 20000)"""
import csv
import sys
import time
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "review_neg_finite"))
from signs import EtaCoeffs, parse_row  # noqa: E402
from exact_crt import exact  # noqa: E402

NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
DATA = HERE.parent / "data"

# row -> (v1 header pattern, v1 PDF page)
V1 = {
    "1^-1 2^2 3^-1": ("++-", 19),
    "2^-1 3^-1 4^2": ("+0+", 19),
    "1^-1 3^3 4^-1": ("+++0", 19),
    "1^-4 2^10 4^-5": ("+++0", 19),
    "1^1 2^-1 4^1 5^-2": ("+0-0-", 20),
    "1^3 2^-7 3^-10 4^1 5^1": ("+-+-++", 20),
    "1^4 2^-4 3^-3 4^-1 5^-10": ("+-+-+--++-", 21),
    "1^9 2^-7 3^-5 4^2 5^-9": ("+-+-+-++--", 22),
    "1^9 2^-7 3^-4 4^1 5^-10": ("+-+-+-+---", 22),
    "1^-1 2^6 3^-2 4^-5 5^-2": ("++--+--+++--", 22),
    "1^-1 2^8 3^-4 4^-9 5^-3": ("++--+--++--+", 22),
    "1^-1 2^8 3^-3 4^-7 5^-1": ("++--+--++--+", 22),
    "1^2 2^1 3^-4 4^-3 5^1": ("+--+--+--++-", 22),
    "1^2 2^3 3^-6 4^-9 5^-4": ("+--++-++--+-", 22),
    "1^3 2^3 3^-4 4^-6 5^-2": ("+--+--++--+-", 23),
    "1^4 2^-1 3^-3 4^-3 5^1": ("+-++--+--++-", 23),
    "1^4 2^-1 3^-3 4^-3 5^2": ("+-++--+--++-", 23),
    "1^5 3^-5 4^-6 5^-1": ("+-++--+--++-", 23),
    "1^6 2^2 3^-4 4^-5 5^-2": ("+-++--+--++-", 23),
    "1^6 2^2 3^-4 4^-5 5^-1": ("+-++--+--++-", 23),
    "1^7 2^-3 3^-4 4^-3 5^1": ("+-+--++-++--", 23),
}

# Phase 2. A row whose v1 pattern holds for n <= NMAX but whose certificate reports a CONFLICT (the main term of a
# class has the sign opposite to the printed one; certify_neg(..., verbose=True) prints the classes) is listed here
# with the pattern of its main terms. That pattern is certified (n >= n0a), so the exact range is extended to
# n0a + lcm of the periods, which then contains a violation of the v1 pattern; the script finds the first one and the
# last violation of the certified pattern.
ASYM = {"1^-1 2^6 3^-2 4^-5 5^-2": "++--"}  # CONFLICT at n = 5 and 7 (mod 12) under the v1 pattern


def html_headers():
    hdr, out = None, {}
    for line in open(HERE.parent / "table_html.txt", encoding="utf-8"):
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        if "/" in line:
            hdr = line.split("/")[1]
            continue
        out.setdefault(line, []).append(hdr)
    return out


def phase2(rec):
    from math import lcm
    row, pat = rec["row"], rec["v1_pattern"]
    asym = ASYM[row]
    rw = parse_row(row)
    w = Fr(sum(e for _, e in rw), 2)
    if w >= 0:
        from certify_pos import certify_pos as cert
    else:
        from certify_neg_finite import certify_neg as cert
    n0a, _ = cert(row, asym, verbose=False, r=Fr(1, 4), sp=Fr(1))
    assert n0a is not None, ("the main-term pattern is not certified", row, asym)
    Q = lcm(len(pat), len(asym))
    N2 = n0a + Q
    a = EtaCoeffs(N2).coeffs(rw)
    c, M = exact(rw, N2)
    assert max(abs(x) for x in c) < M // 2 ** 40
    assert all(int(a[n]) == c[n] for n in range(N2 + 1)), ("exact methods disagree", row)
    want = {"+": 1, "-": -1, "0": 0}
    sg = [(x > 0) - (x < 0) for x in c]
    bad = [n for n in range(N2 + 1) if sg[n] != want[pat[n % len(pat)]]]
    bad_a = [n for n in range(N2 + 1) if sg[n] != want[asym[n % len(asym)]]]
    assert bad, "no violation of the v1 pattern up to n0a + Q: impossible if the certified pattern differs from it"
    assert "0" not in asym and (not bad_a or bad_a[-1] < n0a), "inconsistent with the certificate"
    n_last = bad_a[-1] + 1 if bad_a else 0
    rec.update(exact_range=N2, first_violation=bad[0], violations=len(bad), n0=n0a, rs="r=1/4 s=1",
               eventual_pattern=f"{asym} for n >= {n_last}", verdict="FALSE as printed")
    n = bad[0]
    print(f"phase 2: {row} pattern {asym} of the main terms certified for n >= {n0a}; exact a(n) for n <= {N2} "
          f"(two methods agree): v1 pattern FALSE, first violation n={n} (n mod {len(pat)} = {n % len(pat)}, "
          f"printed '{pat[n % len(pat)]}', sgn a(n) = {sg[n]:+d}), {len(bad)} violations <= {N2}; last violation "
          f"of {asym} is n={n_last - 1}, so {asym} holds for all n >= {n_last}", flush=True)


def main():
    v1 =[l.strip() for l in open(DATA / "rows_pdf_v1.txt") if l.strip()]
    v2 = {l.strip() for l in open(DATA / "rows_pdf_v2025.txt") if l.strip()}
    removed = [r for r in v1 if r not in v2]
    assert sorted(removed) == sorted(V1), "the list of removed rows differs"
    html = html_headers()
    for r, (pat, _) in V1.items():
        if r in html:
            assert html[r] == [pat], (r, html[r], pat)
    print(f"21 removed rows; headers read from the rendered v1 PDF; {sum(r in html for r in V1)} also in the HTML "
          f"transcription, all equal; exact range n <= {NMAX}", flush=True)
    E = EtaCoeffs(NMAX)
    want = {"+": 1, "-": -1, "0": 0}
    out = []
    t0 = time.time()
    for row in removed:
        pat, page = V1[row]
        P = len(pat)
        rw = parse_row(row)
        a = E.coeffs(rw)
        c, M = exact(rw, NMAX)
        assert max(abs(x) for x in c) < M // 2 ** 40
        assert all(int(a[n]) == c[n] for n in range(NMAX + 1)), ("exact methods disagree", row)
        w = Fr(sum(e for _, e in rw), 2)
        bad = [n for n in range(NMAX + 1) if ((c[n] > 0) - (c[n] < 0)) != want[pat[n % P]]]
        rec = {"row": row, "v1_pattern": pat, "v1_page": page, "weight": str(w), "exact_range": NMAX,
               "first_violation": "", "violations": len(bad), "n0": "", "rs": "", "zero_classes": "",
               "eventual_pattern": "", "verdict": ""}
        if bad:
            n = bad[0]
            s = (c[n] > 0) - (c[n] < 0)
            rec["first_violation"] = n
            rec["verdict"] = "FALSE as printed"
            print(f"[{time.time() - t0:.0f}s] {row:26s} {pat:13s} w={str(w):6s} FALSE: first violation n={n} "
                  f"(n mod {P} = {n % P}, printed '{pat[n % P]}', sgn a(n) = {s:+d}); {len(bad)} violations <= {NMAX}",
                  flush=True)
        else:
            from zero_proof import prove
            if w >= 0:
                from certify_pos import certify_pos as cert
                grid = [(Fr(1, 4), Fr(1)), (Fr(1, 8), Fr(1, 2)), (Fr(1, 2), Fr(2)), (Fr(1, 8), Fr(2)),
                        (Fr(1, 2), Fr(1, 2))]
            else:
                from certify_neg_finite import certify_neg as cert
                grid = [(Fr(1, 4), Fr(1)), (Fr(1, 8), Fr(1, 2)), (Fr(1, 2), Fr(2)), (Fr(1, 8), Fr(2)),
                        (Fr(1, 2), Fr(1, 2)), (Fr(1, 2), Fr(4))]
            best = None
            for rr, ss in grid:
                try:
                    n0, _ = cert(row, pat, verbose=False, r=rr, sp=ss)
                except Exception as ex:  # noqa: BLE001
                    n0 = None
                    print(f"    certificate (r={rr}, s={ss}) raised {ex!r:.120}", flush=True)
                if n0 is not None and (best is None or n0 < best[0]):
                    best = (n0, rr, ss)
                if best is not None and best[0] <= 2000:
                    break
            zok = True
            if "0" in pat:
                zok, info = prove(row, pat, verbose=False)
                rec["zero_classes"] = "PROVED" if zok else "NOT PROVED"
            if best is not None:
                rec["n0"], rec["rs"] = best[0], f"r={best[1]} s={best[2]}"
            proved = best is not None and best[0] <= NMAX + 1 and zok
            rec["verdict"] = "PROVED (true as printed)" if proved else "holds to NMAX, not proved"
            print(f"[{time.time() - t0:.0f}s] {row:26s} {pat:13s} w={str(w):6s} no violation <= {NMAX}; "
                  f"certificate n0={rec['n0']} {rec['rs']}; zero classes: {rec['zero_classes'] or 'none'} => "
                  f"{rec['verdict']}", flush=True)
        out.append(rec)
    for rec in out:
        if rec["verdict"] != "holds to NMAX, not proved" or rec["row"] not in ASYM:
            continue
        phase2(rec)
    with open(DATA / "v1_removed.csv", "w", newline="", encoding="utf-8") as f:
        wr = csv.DictWriter(f, fieldnames=list(out[0]))
        wr.writeheader()
        wr.writerows(out)
    from collections import Counter
    print(Counter(o["verdict"] for o in out), flush=True)


if __name__ == "__main__":
    main()
