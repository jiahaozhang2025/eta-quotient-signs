"""Write machine-readable certificates for every row proved by the finite Farey dissection.

For each row of data/certify_w_pos.csv and data/certify_w_neg_finite.csv with verdict PROVED, this reruns the
subclass refinement and the threshold search of scripts/certify_pos.py (w >= 0) or scripts/certify_neg_finite.py
(w < 0) with the (r, s) recorded in the CSV, using the same classes and methods (Row.subclasses, f_terms, N0_for).
It writes

  <out>/rows.csv        one line per row: weight, alpha, r, s, K0, C_w, S_max, B_max (upper endpoints), n0
  <out>/subclasses.csv  one line per subclass: residue, modulus M, lift r2, main group (k, mu, j) list, rate R^2,
                        Lambda (midpoint and radius), number of faster groups and of those that cancel only as a
                        combination, k_req, number of error terms, N0, and Phi(x(N0))/ell(x(N0)) (< 1)

and checks that the largest N0 of each row reproduces the n0 of the CSV.  Nothing in data/ is modified.

Usage: python -P dump_certificates.py [--out DIR] [--data DIR] [--rows ROW1,ROW2,...]
"""
import argparse
import csv
import sys
import time
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "scripts"))
import certify  # noqa: E402
from certify import A  # noqa: E402
from certify_neg_finite import RowNeg  # noqa: E402
from certify_pos import RowPos  # noqa: E402
from flint import arb  # noqa: E402


def parse_note(note):
    parts = dict(x.split("=") for x in note.split()[:2])
    return Fr(parts["r"]), Fr(parts["s"])


def ratio_at(rw, terms, N):
    x = 4 * certify.PI * rw._R * arb(N).sqrt()
    tot = arb(0)
    for coef, b, beta in terms:
        tot += coef * x ** b * (-beta * x).exp()
    return tot / rw.ell(x)


def certify_row(rowstr, pattern, w, r, s, K0=60):
    rw = (RowPos if w >= 0 else RowNeg)(rowstr, K0, r, s)
    P = len(pattern)
    want = {"+": 1, "-": -1}
    subs = []
    worst = 0
    for res in range(P):
        if pattern[res] == "0":
            continue
        for M, r2, gi, lam in rw.subclasses(P, res):
            if gi is None:
                raise RuntimeError(f"{rowstr}: no exponential term on {r2} mod {M}")
            if (lam > 0) != (want[pattern[res]] > 0):
                raise RuntimeError(f"{rowstr}: sign conflict on {r2} mod {M}")
            R2 = rw.groups[gi][0]
            R = A(R2).sqrt()
            terms = rw.f_terms(M, r2, gi, lam)
            ks = sorted({t["k"] for t in rw.groups[gi][1]})
            kreq = max(ks)
            n_faster, n_comb = 0, 0
            for gj in range(gi):
                n_faster += 1
                live = [t for t in rw.groups[gj][1] if not rw.vanishes_on(t, M, r2)]
                if live:
                    n_comb += 1
                    kreq = max(kreq, max(t["k"] for t in live))
            N0 = rw.N0_for(terms, R, kmain=kreq)
            if N0 is None:
                raise RuntimeError(f"{rowstr}: no threshold on {r2} mod {M}")
            rw._R = R
            ph = ratio_at(rw, terms, N0)
            main = [(t["k"], str(t["mu"]), "".join(map(str, t["js"])))
                    for t in rw.groups[gi][1] if not rw.vanishes_on(t, M, r2)]
            subs.append({"row": rowstr, "residue": res, "M": M, "r2": r2,
                         "main_terms": ";".join(f"k={k},mu={mu},j={j}" for k, mu, j in main),
                         "rate_sq": str(R2), "Lambda_mid": lam.mid().str(12), "Lambda_rad": lam.rad().str(3),
                         "faster_groups": n_faster, "faster_cancel_as_combination": n_comb,
                         "k_main_max": max(ks), "k_req": kreq, "n_error_terms": len(terms), "N0": N0,
                         "Phi_over_ell_at_N0_upper": ph.upper().str(6)})
            worst = max(worst, N0)
    n0 = int(-(-(Fr(worst) - rw.alpha) // 1))
    rowinfo = {"row": rowstr, "pattern": pattern, "weight": str(w), "alpha": str(rw.alpha), "r": str(r), "s": str(s),
               "K0": K0, "C_w": rw.Cw.mid().str(8), "S_max_upper": rw.Smax.upper().str(8),
               "B_max_upper": rw.Bmax.upper().str(8), "subclasses": len(subs), "n0": n0}
    return rowinfo, subs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(HERE / "certificates"))
    ap.add_argument("--rows", default="")
    ap.add_argument("--data", default=str(ROOT / "data"))
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    only = set(x.strip() for x in a.rows.split(",") if x.strip())
    data = Path(a.data)
    rows = []
    for name in ("certify_w_pos.csv", "certify_w_neg_finite.csv"):
        for r in csv.DictReader(open(data / name)):
            if r["verdict"] == "PROVED" and (not only or r["row"] in only):
                rows.append(r)
    # exponentially growing classes of the two rows of paper Sec. 7.1-7.2 (data/certify_pos_holo_rows.log); the
    # '0' entries mark the classes n = 2 (mod 3), which are proved in Sec. 7, not zero classes
    for row, n0, note in (("1^5 2^2 3^-3", 172, "r=1/4 s=1"), ("1^2 2^1 3^-2 4^2", 141, "r=1/8 s=1/2")):
        if not only or row in only:
            rows.append({"row": row, "pattern": "+-0+-0", "weight": str(Fr(sum(int(t.split('^')[1])
                         for t in row.split()), 2)), "n0": str(n0), "note": note, "status": "open (Sec. 7 row)"})
    t0 = time.time()
    allrows, allsubs, bad = [], [], []
    for i, r in enumerate(rows):
        rr, ss = parse_note(r["note"])
        info, subs = certify_row(r["row"], r["pattern"], Fr(r["weight"]), rr, ss)
        info["status"] = r["status"]
        if info["n0"] != int(r["n0"]):
            bad.append((r["row"], info["n0"], r["n0"]))
        allrows.append(info)
        allsubs.extend(subs)
        print(f"[{i + 1}/{len(rows)} {time.time() - t0:.0f}s] {r['row']:28s} n0={info['n0']} (csv {r['n0']}) "
              f"subclasses={len(subs)}", flush=True)
    with open(out / "rows.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(allrows[0]))
        w.writeheader()
        w.writerows(allrows)
    with open(out / "subclasses.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(allsubs[0]))
        w.writeheader()
        w.writerows(allsubs)
    print(f"rows {len(allrows)}, subclasses {len(allsubs)}, n0 mismatches {len(bad)}: {bad[:5]}")
    print("RESULT:", "PASS" if not bad else "FAIL")
    return 0 if not bad else 1


if __name__ == "__main__":
    sys.exit(main())
