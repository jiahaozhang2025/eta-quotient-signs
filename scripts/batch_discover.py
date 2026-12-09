"""Run discover.py (discovery mode, refinement started from P = 1) on many eta quotients, in parallel.

  python -P batch_discover.py table        the 447 rows of Table A.1 and the 21 rows of the arXiv version that are
                                           not in it -> ../data/discover_table.csv; compares with the listed patterns
  python -P batch_discover.py census S     every prod_{d<=5} (q^d;q^d)^{e_d} with 1 <= sum|e_d| <= S whose d with
                                           e_d != 0 have gcd 1 (others are F(q^g)) -> ../data/census_S<S>.csv
Results are appended line by line, so an interrupted run resumes where it stopped.  Workers run at idle priority.
"""
import csv
import itertools
import os
import sys
import time
from collections import Counter
from fractions import Fraction as Fr
from math import gcd
from multiprocessing import Pool
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
DATA = HERE.parent / "data"
WORKERS = 8
FIELDS = ["row", "weight", "alpha", "status", "period", "pattern", "classes", "leaves", "Mstar", "n1", "rs",
          "exact_to", "first_violation", "last_violation", "note", "seconds"]


def set_idle():
    if sys.platform == "win32":
        import ctypes
        k = ctypes.windll.kernel32
        k.GetCurrentProcess.restype = ctypes.c_void_p
        k.SetPriorityClass.argtypes = [ctypes.c_void_p, ctypes.c_uint32]
        k.SetPriorityClass(k.GetCurrentProcess(), 0x40)  # IDLE_PRIORITY_CLASS


def work(s):
    import discover
    try:
        return discover.discover(s)
    except Exception as ex:  # noqa: BLE001
        return {"row": s, "status": "error", "note": repr(ex)[:300]}


def rowstr(e):
    return " ".join(f"{d}^{x}" for d, x in zip(range(1, 6), e) if x)


def census_rows(S):
    out = []
    for e in itertools.product(range(-S, S + 1), repeat=5):
        t = sum(abs(x) for x in e)
        if t == 0 or t > S:
            continue
        g = 0
        for d, x in zip(range(1, 6), e):
            if x:
                g = gcd(g, d)
        if g == 1:
            out.append(rowstr(e))
    return out


def table_rows():
    rows = [(r["row"], r["pattern"], "A.1") for r in csv.DictReader(open(DATA / "predict_v2025.csv"))]
    rows += [(r["row"], r["v1_pattern"], "v1") for r in csv.DictReader(open(DATA / "v1_removed.csv"))]
    return rows


def run(rows, out_csv):
    done = set()
    if out_csv.exists():
        done = {r["row"] for r in csv.DictReader(open(out_csv, encoding="utf-8"))}
    todo = [s for s in rows if s not in done]
    print(f"{len(rows)} quotients, {len(done)} already done, {len(todo)} to do", flush=True)
    new = not out_csv.exists()
    t0 = time.time()
    with open(out_csv, "a", newline="", encoding="utf-8") as fh:
        wr = csv.DictWriter(fh, fieldnames=FIELDS, extrasaction="ignore")
        if new:
            wr.writeheader()
        with Pool(WORKERS, initializer=set_idle) as pool:
            for i, res in enumerate(pool.imap_unordered(work, todo, chunksize=2), 1):
                wr.writerow(res)
                fh.flush()
                if i % 200 == 0 or i == len(todo):
                    print(f"  {i}/{len(todo)}  {time.time() - t0:.0f}s", flush=True)


def summarize_table():
    listed = {s: (p, src) for s, p, src in table_rows()}
    res = {r["row"]: r for r in csv.DictReader(open(DATA / "discover_table.csv", encoding="utf-8"))}
    verdict = Counter()
    lines = []
    for s, (pat, src) in listed.items():
        r = res[s]
        got = r["pattern"]
        if got == pat:
            v = "same pattern"
        elif len(got) == len(pat) and all(g == p or g == "H" for g, p in zip(got, pat)):
            v = "same pattern, H classes"
        else:
            v = f"different: {got}"
        verdict[(src, v.split(":")[0], r["status"])] += 1
        if src == "v1" or not v.startswith("same pattern") or r["status"] not in ("purely periodic", "partial"):
            lines.append(f"  {src:4s} {s:28s} listed {pat:14s} found {got:14s} {r['status']:32s} "
                         f"n1={r['n1']} last violation={r['last_violation']}")
    print("Discovery mode on the rows of Table A.1 and of the arXiv version (P = 1, K0 = 60):")
    for k, v in sorted(verdict.items()):
        print(f"  {k}: {v}")
    print("\n".join(lines))


def summarize_census(S):
    res = list(csv.DictReader(open(DATA / f"census_S{S}.csv", encoding="utf-8")))
    listed = {s: (p, src) for s, p, src in table_rows()}
    print(f"Census: {len(res)} quotients prod_(d<=5) (q^d;q^d)^(e_d), 1 <= sum|e_d| <= {S}, gcd of the d equal to 1")
    print("  status:", dict(sorted(Counter(r["status"] for r in res).items())))
    full = [r for r in res if r["status"] in ("purely periodic", "eventually periodic",
                                              "eventual (n1 beyond exact range)")]
    print("  fully resolved, by least eventual period:", dict(sorted(Counter(int(r["period"]) for r in full).items())))
    print("  fully resolved with a 0 in the eventual pattern:", sum(1 for r in full if "0:" in r["classes"]),
          "; largest modulus M*:", max(int(r["Mstar"]) for r in full),
          "; largest n1:", max(int(r["n1"]) for r in full),
          "; largest time per quotient (s):", max(float(r["seconds"]) for r in res))
    print("  by weight (all / fully resolved):",
          {w: (sum(1 for r in res if r["weight"] == w), sum(1 for r in full if r["weight"] == w))
           for w in sorted({r["weight"] for r in res}, key=lambda x: float(Fr(x)))})
    pure = [r for r in full if r["status"] == "purely periodic" and int(r["period"]) >= 2]
    inA = [r for r in pure if r["row"] in listed]
    print(f"  purely periodic with period >= 2: {len(pure)}; of these in Table A.1 or the arXiv table: {len(inA)}")
    late = sorted((r for r in full if r["status"] == "eventually periodic"), key=lambda r: (-int(r["last_violation"]), r["row"]))
    print(f"  eventually but not purely periodic: {len(late)}; latest last violations:")
    for r in late[:25]:
        print(f"    {r['row']:28s} period {r['period']:>3s} {r['pattern'][:24]:24s} last violation {r['last_violation']}"
              f" (n1={r['n1']})")
    # rows of the two tables inside the box, and purely periodic quotients that are not listed
    box = set(census_rows(S))
    inbox = {s: v for s, v in listed.items() if s in box}
    found = {r["row"]: r for r in res}
    agree = sum(1 for s, (p, _) in inbox.items() if found[s]["pattern"] == p)
    print(f"  rows of Table A.1 / arXiv table inside the box: "
          f"{sum(1 for v in inbox.values() if v[1] == 'A.1')} / {sum(1 for v in inbox.values() if v[1] == 'v1')}; "
          f"pattern found = pattern listed for {agree}")
    for s, (p, src) in sorted(inbox.items()):
        if found[s]["pattern"] != p:
            print(f"    {src} {s}: listed {p}, found {found[s]['pattern']} ({found[s]['status']})")
    new = [r for r in pure if r["row"] not in listed]
    print(f"  purely periodic with period >= 2 and not listed: {len(new)}; by period:",
          dict(sorted(Counter(int(r["period"]) for r in new).items())))
    with open(DATA / f"census_S{S}_unlisted_periodic.csv", "w", newline="", encoding="utf-8") as fh:
        wr = csv.DictWriter(fh, fieldnames=FIELDS, extrasaction="ignore")
        wr.writeheader()
        for r in sorted(new, key=lambda r: (int(r["period"]), r["row"])):
            wr.writerow(r)
    part = [r for r in res if r["status"] in ("partial", "no principal terms", "too fine", "error")]
    print("  not fully resolved:", dict(sorted(Counter(r["status"] for r in part).items())),
          "; classes H in", sum(1 for r in part if "H" in (r.get("classes") or "")),
          "quotients, U in", sum(1 for r in part if "U" in (r.get("classes") or "")),
          ", ? in", sum(1 for r in part if "?" in (r.get("classes") or "")))


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "table":
        if len(sys.argv) < 3 or sys.argv[2] != "--summary":
            run([s for s, _, _ in table_rows()], DATA / "discover_table.csv")
        summarize_table()
    elif mode == "census":
        S = int(sys.argv[2])
        if len(sys.argv) < 4 or sys.argv[3] != "--summary":
            run(census_rows(S), DATA / f"census_S{S}.csv")
        summarize_census(S)
