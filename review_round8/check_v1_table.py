"""Referee scratch: compare writeup/v1_table.tex with data/discover_table.csv and data/v1_removed.csv."""
import csv
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
disc = {r["row"]: r for r in csv.DictReader(open(ROOT / "data" / "discover_table.csv", encoding="utf-8"))}
v1 = list(csv.DictReader(open(ROOT / "data" / "v1_removed.csv", encoding="utf-8")))
lines = [l for l in open(ROOT / "writeup" / "v1_table.tex", encoding="utf-8") if re.match(r"^\d+ &", l)]
print(len(lines), len(v1))
bs = chr(92)
for l, r in zip(lines, v1):
    l = l.rstrip()
    if l.endswith(bs + bs):
        l = l[:-2]
    f = [x.strip() for x in l.split("&")]
    d = disc[r["row"]]
    m = re.search(r"texttt\{(.*)\}", f[6])
    ev = m.group(1)
    n1 = f[7]
    last = f[8]
    ok = ev == d["pattern"] and n1 == d["n1"]
    print(f[0], r["row"], ev, n1, last, "| csv:", d["pattern"], d["n1"], d["last_violation"], d["status"],
          d["exact_to"], "OK" if ok else "MISMATCH", "| v1:", r["verdict"], r["first_violation"], f[5])
