"""Landscape of the open conjectures (2025 table minus the 72 Jin-Yao-Zhou cases).

For each row: weight, period/pattern, dominant cusp classes k (largest g(k) = sqrt(Delta(k))/k, see cusps.py),
the gap in exponential rate pi*sqrt(2/3)*(g1 - g2) between the best and second-best classes, and whether
the best rate is attained by several k (exact tie). Writes ../data/open_v2025.csv.
"""
import csv
from collections import Counter
from fractions import Fraction as Fr
from math import gcd, lcm, pi, sqrt
from pathlib import Path

from cusps import delta

HERE = Path(__file__).resolve().parent.parent
DATA = HERE / "data"


def parse_row(s):
    return tuple((int(t.split("^")[0]), int(t.split("^")[1])) for t in s.split())


def classes(row, maxk=60):
    out = {}
    for k in range(1, maxk + 1):
        D = delta(row, k)
        if D > 0:
            out[k] = D / (k * k)  # g(k)^2, exact
    return out


def main():
    rows = {r["row"]: r for r in csv.DictReader(open(DATA / "rows_v2025_10000.csv"))}
    proved = {l.split("|")[2].strip() for l in open(DATA / "jyz_proved.txt") if not l.startswith("#") and l.strip()}
    out = []
    for s, r in rows.items():
        row = parse_row(s)
        pats = r["matched"].split(";")
        # the listed pattern is the shortest matched header (all matched ones agree up to repetition)
        pat = min(pats, key=len)
        c = classes(row)
        vals = sorted(set(c.values()), reverse=True)
        if not vals:  # holomorphic at every cusp: no exponential growth
            maxD = max(delta(row, k) for k in range(1, 61))
            out.append({"row": s, "status": "proved (JYZ)" if s in proved else "open",
                        "weight": str(Fr(sum(e for _, e in row), 2)), "period": len(pat), "pattern": pat,
                        "top_k": "holomorphic" + (" (Delta=0 somewhere)" if maxD == 0 else ""), "rate1": "0",
                        "second_k": "", "rate2": "0", "gap": "0", "lcm_top": 0})
            continue
        g1 = vals[0]
        top = sorted(k for k, v in c.items() if v == g1)
        top_min = [k for k in top if not any(k % j == 0 and j != k for j in top)]  # minimal ks
        g2 = vals[1] if len(vals) > 1 else Fr(0)
        second = sorted(k for k, v in c.items() if v == g2)
        rate = lambda g: pi * sqrt(2 / 3) * sqrt(g)
        out.append({
            "row": s, "status": "proved (JYZ)" if s in proved else "open",
            "weight": str(Fr(sum(e for _, e in row), 2)), "period": len(pat), "pattern": pat,
            "top_k": " ".join(map(str, top_min)), "rate1": f"{rate(g1):.6f}",
            "second_k": " ".join(map(str, second[:3])), "rate2": f"{rate(g2):.6f}",
            "gap": f"{rate(g1) - rate(g2):.6f}",
            "lcm_top": lcm(*top_min),
        })
    with open(DATA / "open_v2025.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    op = [o for o in out if o["status"] == "open"]
    print(len(out), "rows,", len(op), "open")
    wt = Counter()
    for o in op:
        wv = Fr(o["weight"])
        wt["weight<0" if wv < 0 else "weight=0" if wv == 0 else "weight>0"] += 1
    print("weights of open rows:", dict(wt))
    print("open rows by #minimal top classes:", Counter("holo" if o["top_k"].startswith("holo") else len(o["top_k"].split()) for o in op))
    print("open rows: period == lcm(top k)?", Counter(o["period"] == o["lcm_top"] for o in op))
    print("open rows: (period, top k) most common:", Counter((o["period"], o["top_k"]) for o in op).most_common(25))
    gaps = sorted(op, key=lambda o: float(o["gap"]))
    print("smallest gaps (open, unique top class):")
    for o in [g for g in gaps if len(g["top_k"].split()) == 1 and not g["top_k"].startswith("holo")][:25]:
        print(f'  {o["row"]:28s} {o["period"]:>2}/{o["pattern"]:14s} w={o["weight"]:>5} top k={o["top_k"]:4s} r1={o["rate1"]} second k={o["second_k"]:6s} r2={o["rate2"]} gap={o["gap"]}')
    print("bins of gap (open, unique top class):", Counter(
        "<0.02" if float(o["gap"]) < 0.02 else "<0.05" if float(o["gap"]) < 0.05 else "<0.1" if float(o["gap"]) < 0.1 else ">=0.1"
        for o in op if len(o["top_k"].split()) == 1 and not o["top_k"].startswith("holo")))


if __name__ == "__main__":
    main()
