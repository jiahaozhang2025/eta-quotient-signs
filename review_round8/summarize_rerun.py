"""Referee scratch: summarize the three rerun_*.log files (cuts, merged classes, overlaps, groups)."""
import ast
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
rows = []
for f in sorted(HERE.glob("rerun_*.log")):
    for line in open(f, encoding="utf-8"):
        if line.startswith("   CUTS") or line.startswith("done"):
            continue
        name = line[:30].strip()
        cuts = int(re.search(r"cuts=(\d+)", line).group(1))
        nomain = re.search(r"nomain=(\S+)", line).group(1)
        merged = ast.literal_eval(re.search(r"merged=(\[.*?\]) groups", line).group(1) or "[]") \
            if "merged=None" not in line else []
        groups = ast.literal_eval(re.search(r"groups=(\[.*?\]) DIFF", line).group(1))
        status = line[31:66].strip()
        pat = re.search(r"pat=(\S+)", line).group(1)
        diff = re.search(r"DIFF=(\[.*\])", line).group(1)
        rows.append((name, status, pat, cuts, nomain, merged, groups, diff))
print("rows:", len(rows), " with DIFF:", sum(1 for r in rows if r[7] != "[]"))
cut_rows = [r for r in rows if r[3] > 0]
print("rows with cut leaves:", len(cut_rows), " total cut leaves:", sum(r[3] for r in cut_rows))
print("  statuses of rows with cuts:", {s: sum(1 for r in cut_rows if r[1] == s) for s in {r[1] for r in cut_rows}})
print("  cut rows whose pattern has no 0:", [r[0] for r in cut_rows if "0" not in r[2]])
# overlaps among merged classes
ov = []
for r in rows:
    m = r[5]
    for i in range(len(m)):
        for j in range(i + 1, len(m)):
            (d1, a1), (d2, a2) = m[i], m[j]
            from math import gcd
            if (a1 - a2) % gcd(d1, d2) == 0:
                ov.append((r[0], m[i], m[j]))
print("overlapping merged classes:", ov[:10], len(ov))
allg = sorted({g for r in rows for g in r[6]})
print("groups used by holo_test (M, Q, index):", allg)
print("max merged modulus:", max((d for r in rows for d, _ in r[5]), default=None))
for r in cut_rows:
    print(f"  {r[0]:28s} {r[2]:14s} cuts={r[3]} nomain={r[4]} merged={r[5]}")
