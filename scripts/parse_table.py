"""Parse Table 1 (Appendix A) of Bringmann-Han-Heim-Kane, arXiv:2409.07164v1, from the
pdftotext -layout output (../source.txt, lines of the appendix).

The layout text loses superscripts: "1-1 24 3-3 41" means f1^-1 f2^4 f3^-3 f4^1, and some
rows are fused ("1102-23-44-251" = 1^10 2^-2 3^-4 4^-2 5^1). Rows of different table
columns are interleaved, so this script does NOT try to assign rows to sign patterns.
It only collects (a) every row (exponent vector) and (b) every header pattern.
The assignment of rows to patterns is decided later from the computed coefficients
(signs.py), and cross-checked with the HTML-derived list in ../table_html.txt.

Parsing rules
  * cells are separated by 2+ spaces; tokens inside a cell by single spaces;
  * a token is parsed (with backtracking) as a run of (base, exponent) pairs with
    base in 1..5 strictly increasing inside the token, exponent a nonzero integer with
    |e| <= 10 (the largest exponent in the table is 10);
  * consecutive pairs inside one cell form one row until the base fails to increase;
  * a header is a token "P/" and a pattern is a token of +,-,0 characters starting with +.
Usage: python -P parse_table.py v1|v2025
Writes ../data/rows_pdf_<tag>.txt (one row per line, "1^a 2^b ...") and ../data/headers_pdf_<tag>.txt.
"""
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
# (text file, first line, last line, output tag): v1 = arXiv:2409.07164v1; v2025 = the May 2025 version
# on G.-N. Han's web page (irma.math.unistra.fr/~guoniu/papers/p122signch.pdf), which revises the table.
VERSIONS = {"v1": ("source.txt", 1373, 1767), "v2025": ("han_version/p122.txt", 1401, 1776)}


def parse_token(tok):
    """All parses of tok as (base, exp) pairs with strictly increasing bases."""
    out = []

    def rec(i, prev, acc):
        if i == len(tok):
            out.append(list(acc))
            return
        b = tok[i]
        if not b.isdigit() or not (1 <= int(b) <= 5) or int(b) <= prev:
            return
        j = i + 1
        sign = 1
        if j < len(tok) and tok[j] == "-":
            sign, j = -1, j + 1
        for k in (j + 1, j + 2):  # exponent has 1 or 2 digits
            if k <= len(tok) and tok[j:k].isdigit() and tok[j] != "0":
                e = int(tok[j:k])
                if 1 <= e <= 10:
                    rec(k, int(b), acc + [(int(b), sign * e)])

    rec(0, 0, [])
    return out


def fmt(row):
    return " ".join(f"{b}^{e}" for b, e in row)


def main():
    tag = sys.argv[1] if len(sys.argv) > 1 else "v1"
    fname, LO, HI = VERSIONS[tag]
    lines = (HERE / fname).read_bytes().decode("latin-1").split(chr(10))
    rows, headers, problems = [], [], []
    for ln in lines[LO - 1:HI]:
        ln = ln.replace("\x0c", "")
        s = ln.strip()
        if re.fullmatch(r"\d{1,2}", s):  # page number
            continue
        for cell in re.split(r"\s{2,}", s):
            cur, prev = [], 0
            for tok in cell.split(" "):
                if not tok:
                    continue
                if re.fullmatch(r"\d+/", tok):
                    headers.append(("P", int(tok[:-1])))
                    continue
                if re.fullmatch(r"\+[+\-0]*", tok):
                    headers.append(("pat", tok))
                    continue
                parses = parse_token(tok)
                if not parses:
                    problems.append((ln, tok))
                    continue
                if len(parses) > 1:
                    problems.append((ln, tok + "  AMBIGUOUS " + " | ".join(fmt(p) for p in parses)))
                for b, e in parses[0]:
                    if b <= prev and cur:
                        rows.append(cur)
                        cur = []
                    cur.append((b, e))
                    prev = b
            if cur:
                rows.append(cur)
    pats = [h[1] for h in headers if h[0] == "pat"]
    (HERE / "data").mkdir(exist_ok=True)
    (HERE / "data" / f"rows_pdf_{tag}.txt").write_text("\n".join(fmt(r) for r in rows) + "\n")
    (HERE / "data" / f"headers_pdf_{tag}.txt").write_text("\n".join(pats) + "\n")
    print(f"{len(rows)} rows ({len(set(fmt(r) for r in rows))} distinct), {len(pats)} patterns")
    for ln, tok in problems:
        print("PROBLEM:", repr(tok), "| line:", ln.strip()[:100])


if __name__ == "__main__":
    main()
