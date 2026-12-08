"""Run certify_neg_finite on every row of weight <= -1/2 (open rows; JYZ rows as a check), trying a few (r, s).
This replaces the Zuckerman-based certificates of batch_certify.py / batch_certify_zeros.py by unconditional ones.
Writes ../data/certify_w_neg_finite.csv.  Zero residues are skipped here (proved by zero_proof.py, which uses
modularity and a Sturm bound, not Zuckerman)."""
import csv
import sys
import time
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from batch_certify import check_patterns  # noqa: E402
from certify_neg_finite import certify_neg  # noqa: E402

DATA = Path(__file__).resolve().parent.parent / "data"
EXACT_MAX = 10000
# (1/2, 4) added after review 6: a larger s raises y_min and so lowers C_w (finding 4); it brings every row below 10^4
GRID = [(Fr(1, 4), Fr(1)), (Fr(1, 8), Fr(1, 2)), (Fr(1, 2), Fr(2)), (Fr(1, 8), Fr(2)), (Fr(1, 2), Fr(1, 2)),
        (Fr(1, 2), Fr(4))]


def main():
    rows = [r for r in csv.DictReader(open(DATA / "predict_v2025.csv")) if Fr(r["weight"]) <= Fr(-1, 2)]
    check_patterns(rows)
    zero_ok = {z["row"]: z["verdict"] for z in csv.DictReader(open(DATA / "zero_proofs.csv"))}
    out = []
    t0 = time.time()
    for i, r in enumerate(rows):
        best, note, rep_best = None, "", None
        for rr, ss in GRID:
            try:
                n0, rep = certify_neg(r["row"], r["pattern"], verbose=False, r=rr, sp=ss)
            except Exception as ex:  # noqa: BLE001
                n0, rep = None, [repr(ex)[:200]]
            if n0 is not None and (best is None or n0 < best[0]):
                best, rep_best = (n0, rr, ss), rep
            if rep_best is None:
                rep_best = rep
            if best is not None and best[0] <= 2000:
                break
        if best is None:
            verdict = "FAILED"
            note = " | ".join(x for x in rep_best if "None" in x or "CONFLICT" in x or "no exp" in x or "Error" in x)[:300]
            n0 = None
        else:
            n0 = best[0]
            verdict = "PROVED" if n0 <= EXACT_MAX + 1 else "needs exact check to n0"
            if "0" in r["pattern"] and verdict == "PROVED" and zero_ok.get(r["row"]) != "PROVED":
                verdict = "zero residues not proved"
            note = f"r={best[1]} s={best[2]}"
            # subclasses where a faster group cancelling only as a group sets the arc requirement (review 6, finding 1)
            nk = 0
            for x in rep_best:
                if "main k=" in x:
                    ks = [int(v) for v in x.split("main k=[")[1].split("]")[0].split(",")]
                    if int(x.split("k needed in sum <= ")[1].split(")")[0]) > max(ks):
                        nk += 1
            if nk:
                note += f" kreq>kmain in {nk} subclasses"
        out.append({"row": r["row"], "status": r["status"], "pattern": r["pattern"], "weight": r["weight"],
                    "n0": n0, "exact_checked_to": EXACT_MAX, "verdict": verdict, "note": note})
        print(f"[{i + 1}/{len(rows)} {time.time() - t0:.0f}s] {r['status']:13s} {r['row']:28s} {r['pattern']:14s} "
              f"w={r['weight']:5s} n0={n0} {verdict} {note}", flush=True)
    with open(DATA / "certify_w_neg_finite.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    print(Counter((o["status"], o["verdict"]) for o in out))


if __name__ == "__main__":
    main()
