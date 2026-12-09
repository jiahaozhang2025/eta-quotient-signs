"""Tabulate the groups found by taskC_zero_classes.py in the format of Table tab:groups of the paper
(M, Q', index, cusps, #rows of Table rows (status open), #rows of JYZ, largest max(0, w kappa/12)).
Usage: python taskC_table.py [tag]"""
import csv
import os
import sys
from fractions import Fraction as Fr

from common import HERE, ROOT

PAPER = """9 3 24 4 0 1 1
16 4 48 6 0 2 2
18 3 72 8 0 2 6
25 5 120 12 1 0 10
36 3 144 12 0 2 0
36 6 144 12 18 4 18
48 4 192 12 0 2 8
80 4 288 12 0 1 0
50 5 360 24 0 3 0
64 8 384 24 0 6 64
81 9 648 36 1 0 0
100 5 720 36 0 1 0
100 10 720 36 11 0 60
128 8 768 32 0 4 96
180 6 864 24 4 0 0
144 12 1152 48 7 0 48
288 12 2304 64 2 0 0
225 15 2880 96 1 0 0
300 10 2880 72 1 0 0
450 15 8640 192 1 0 0
576 24 9216 192 2 1 384
2880 24 55296 384 1 0 0"""


def main():
    tag = sys.argv[1] if len(sys.argv) > 1 else "all"
    C = list(csv.DictReader(open(os.path.join(HERE, f"taskC_{tag}.csv"))))
    st = {r["row"]: r["status"] for r in csv.DictReader(open(os.path.join(ROOT, "data", "predict_v2025.csv")))}
    tab = {}
    for c in C:
        if c["status"] != "OK":
            continue
        key = (int(c["M"]), int(c["Qp"]), int(c["kappa"]), int(c["cusps"]))
        t = tab.setdefault(key, [0, 0, Fr(0)])
        if st[c["row"]] == "open":
            t[0] += 1
        else:
            t[1] += 1
        t[2] = max(t[2], Fr(c["bound"]))
    paper = {}
    for line in PAPER.splitlines():
        v = list(map(int, line.split()))
        paper[tuple(v[:4])] = v[4:]
    lines = ["M Q' kappa cusps | mine: open JYZ maxbound | paper: open JYZ maxbound"]
    for key in sorted(set(tab) | set(paper), key=lambda k: (k[2], k[0])):
        m = tab.get(key)
        p = paper.get(key)
        ms = f"{m[0]} {m[1]} {m[2]}" if m else "-"
        ps = f"{p[0]} {p[1]} {p[2]}" if p else "-"
        flag = "" if (m and p and m[0] == p[0] and m[1] == p[1] and m[2] == p[2]) else "   <-- differs"
        lines.append(f"{key[0]} {key[1]} {key[2]} {key[3]} | {ms} | {ps}{flag}")
    txt = "\n".join(lines)
    print(txt)
    open(os.path.join(HERE, f"taskC_{tag}_table.txt"), "w").write(txt + "\n")


if __name__ == "__main__":
    main()
