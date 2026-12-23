"""Generate the paper's row tables from the certificate CSVs, so that every number in them comes straight from the data.

  rows_table.tex : table S1 of supplement.tex: the 375 rows of Table A.1 of BHHK not proved by Jin-Yao-Zhou (label tab:rows)
  jyz_table.tex  : table S2 of supplement.tex: the 72 rows of Jin-Yao-Zhou, with our independent proofs (label tab:jyz, Remark rem:jyz)
  v1_table.tex   : the 21 rows of arXiv:2409.07164v1 not in Table A.1 (label tab:v1, Proposition prop:v1),
                   from ../data/v1_removed.csv (scripts/v1_removed.py) and ../data/discover_table.csv
                   (scripts/batch_discover.py table)

Run: python -X utf8 make_tables.py"""
import csv
import re
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data"

HOLO = {  # rows with polynomial-growth residue classes (Sec. 7): method, n0, (r, s)
    "1^5 2^2 3^-3": ("H", "172", "1/4, 1"),
    "1^2 2^1 3^-2 4^2": ("H", "141", "1/8, 1/2"),
    "1^4 2^4 3^-2": ("H", "29", ""),
}
EARLIER = {  # earlier proofs of rows of the table
    "1^4 2^4 3^-2": "\\cite[Thm.~1.3]{BHHKhol}",
    "1^2 5^-3": "\\cite[Thm.~1.2(7)]{HHMWXY}",
    "1^9 3^-9": "\\cite[Thm.~1.2(8)]{HHMWXY}",
    "1^1 2^-2 3^-3": "\\cite{KS}",
    "1^3 2^-2 3^3": "\\cite[Thm.~1.2]{BHHKhol}",
    "1^4 2^2 4^-2": "\\cite[Thm.~1.4(1)]{BHHKhol}",
    "1^4 2^4 4^-3": "\\cite[Thm.~1.4(2)]{BHHKhol}",
    "2^1 5^-1": "\\cite{HHMWXY}",
    "1^-1 2^2 5^-1": "\\cite{HHMWXY}",
    "1^2 2^-1 4^-1": "\\cite{HHMWXY}",
    "1^3 3^-2": "\\cite{HHMWXY}",
    "1^2 2^-1 3^-2": "\\cite{HHMWXY}",
    "1^4 2^-2 4^-1": "\\cite{HHMWXY}",
}
NOT_CERTIFIED_JYZ = {"1^3 2^-2 3^3", "1^4 2^2 4^-2", "1^4 2^4 4^-3"}  # holomorphic; proved in BHHKhol


def tex_row(s):
    return r"\,".join(f"{t.split('^')[0]}^{{{t.split('^')[1]}}}" for t in s.split())


def tex_frac(x):
    x = Fr(x)
    if x.denominator == 1:
        return f"{x.numerator}"
    return f"{'-' if x < 0 else ''}\\tfrac{{{abs(x.numerator)}}}{{{x.denominator}}}"


def tex_rs(note):
    m = re.search(r"r=(\S+) s=(\S+)", note)
    assert m, note
    return f"$({Fr(m.group(1))},{Fr(m.group(2))})$"


def method_of(row, pat, w, neg, pos, zero):
    if row in HOLO:
        meth, n0, rs = HOLO[row]
        rs = tex_rs("r={} s={}".format(*rs.split(", "))) if rs else "--"
    else:
        c = neg[row] if Fr(w) < 0 else pos[row]
        assert c["verdict"] == "PROVED", row
        meth, n0, rs = ("N" if Fr(w) < 0 else "P"), c["n0"], tex_rs(c["note"])
    if "0" in pat:
        assert zero[row]["verdict"] == "PROVED", row
        meth += "+Z"
    return meth, n0, rs


def main():
    pred = list(csv.DictReader(open(DATA / "predict_v2025.csv", encoding="utf-8")))
    assert len(pred) == 447
    neg = {r["row"]: r for r in csv.DictReader(open(DATA / "certify_w_neg_finite.csv"))}
    pos = {r["row"]: r for r in csv.DictReader(open(DATA / "certify_w_pos.csv"))}
    zero = {r["row"]: r for r in csv.DictReader(open(DATA / "zero_proofs.csv"))}

    # ---- the 375 rows not proved by JYZ
    lines, counts = [], {}
    for i, r in enumerate([r for r in pred if r["status"] == "open"], 1):
        row, pat, w = r["row"], r["pattern"], r["weight"]
        meth, n0, rs = method_of(row, pat, w, neg, pos, zero)
        counts[meth] = counts.get(meth, 0) + 1
        lines.append(f"{i} & ${tex_row(row)}$ & {len(pat)} & \\texttt{{{pat}}} & ${tex_frac(w)}$ & {meth} & {rs} & "
                     f"{n0} & {EARLIER.get(row, '')} \\\\")
    assert len(lines) == 375
    head = r"""\begin{longtable}{rlrlrlcrl}
\caption{The 375 rows of Table~A.1 of \cite{BHHK} not proved in \cite{JYZ}, numbered in the order of \script{predict\_v2025.csv},
with the period, the pattern and the weight $w$. Method: P, N = Theorem~\ref{P-thm:cert} (for $w\ge0$, resp.\ $w<0$),
with the dissection parameters $(r,s)$ of Theorem~\ref{P-thm:dissection}; Z = vanishing classes
(Proposition~\ref{P-prop:zero}); H = classes of polynomial growth (\S\ref{P-sec:holo}). $n_0$: the analytic argument
covers $n\ge n_0$ (for the first two H rows: on the exponentially growing classes; for $1^4 2^4 3^{-2}$:
Proposition~\ref{P-prop:row144}); all $n\le10^4$ are checked exactly (Computation~\ref{P-comp:exact}). Last column:
proofs earlier than the paper (\S\ref{P-sec:conjectures}).}
\label{tab:rows}\\
\hline
\# & row & period & pattern & $w$ & method & $(r,s)$ & $n_0$ & earlier proof \\ \hline
\endfirsthead
\hline
\# & row & period & pattern & $w$ & method & $(r,s)$ & $n_0$ & earlier proof \\ \hline
\endhead
\hline
\endfoot
"""
    (HERE / "rows_table.tex").write_text(head + "\n".join(lines) + "\n\\end{longtable}\n", encoding="utf-8")
    print("375 rows:", counts)

    # ---- the 72 rows of JYZ
    lines, counts = [], {}
    for i, r in enumerate([r for r in pred if r["status"] == "proved (JYZ)"], 1):
        row, pat, w = r["row"], r["pattern"], r["weight"]
        if row in NOT_CERTIFIED_JYZ:
            meth, n0, rs = "--", "--", "--"
        else:
            meth, n0, rs = method_of(row, pat, w, neg, pos, zero)
        counts[meth] = counts.get(meth, 0) + 1
        lines.append(f"{i} & ${tex_row(row)}$ & {len(pat)} & \\texttt{{{pat}}} & ${tex_frac(w)}$ & {meth} & {rs} & "
                     f"{n0} & {EARLIER.get(row, '')} \\\\")
    assert len(lines) == 72
    head = r"""\begin{longtable}{rlrlrlcrl}
\caption{The 72 rows of Table~A.1 of \cite{BHHK} proved in \cite{JYZ}, with the independent proofs used in the paper
(notation as in Table~\ref{tab:rows}; ``--'': proved in \cite{BHHKhol}). The last column lists proofs earlier than
\cite{JYZ}.}
\label{tab:jyz}\\
\hline
\# & row & period & pattern & $w$ & method & $(r,s)$ & $n_0$ & earlier proof \\ \hline
\endfirsthead
\hline
\# & row & period & pattern & $w$ & method & $(r,s)$ & $n_0$ & earlier proof \\ \hline
\endhead
\hline
\endfoot
"""
    (HERE / "jyz_table.tex").write_text(head + "\n".join(lines) + "\n\\end{longtable}\n", encoding="utf-8")
    print("72 JYZ rows:", counts)

    # ---- the 21 rows of the arXiv version that are not in Table A.1 (Proposition prop:v1), with the eventual
    #      patterns found by discovery mode (Computation comp:discover, ../data/discover_table.csv)
    v1 = list(csv.DictReader(open(DATA / "v1_removed.csv", encoding="utf-8")))
    assert len(v1) == 21
    disc = {r["row"]: r for r in csv.DictReader(open(DATA / "discover_table.csv", encoding="utf-8"))}
    lines, counts = [], {}
    for i, r in enumerate(v1, 1):
        pat, verdict = r["v1_pattern"], r["verdict"]
        counts[verdict] = counts.get(verdict, 0) + 1
        assert verdict in ("FALSE as printed", "PROVED (true as printed)"), (r["row"], verdict)
        d = disc[r["row"]]
        assert d["status"] in ("purely periodic", "eventually periodic", "eventual (n1 beyond exact range)"), d
        ev, n1 = d["pattern"], int(d["n1"])
        if verdict.startswith("PROVED"):
            assert ev == pat and d["status"] == "purely periodic"
            last = "--"
        elif r["eventual_pattern"]:          # the row of Proposition prop:v1(c), checked exactly to n = 86181
            assert r["eventual_pattern"] == f"{ev} for n >= 73184"
            assert n1 <= 86181, n1           # so the exact range of Computation comp:v1(b) reaches n1
            last = "73183"
        elif d["status"] == "eventual (n1 beyond exact range)":
            last = f"$\\ge{d['last_violation']}^*$"
        else:
            last = d["last_violation"] if d["last_violation"] != "" else "--"
        lines.append(f"{i} & ${tex_row(r['row'])}$ & {len(pat)} & \\texttt{{{pat}}} & ${tex_frac(r['weight'])}$ & "
                     f"{r['first_violation'] or '--'} & \\texttt{{{ev}}} & {n1} & {last} \\\\")
    head = r"""\begin{tabular}{rlrlrrlrr}
\hline
\# & row & $P$ & listed pattern & $w$ & first violation & eventual pattern & $n_1$ & last exception \\ \hline
"""
    (HERE / "v1_table.tex").write_text(head + "\n".join(lines) + "\n\\hline\n\\end{tabular}\n", encoding="utf-8")
    print("21 v1 rows:", counts)


if __name__ == "__main__":
    main()
