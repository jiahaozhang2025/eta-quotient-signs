"""Review 6 scratch: rerun certify_neg on all 225 rows of weight <= -1/2 with several parameter sets and compare
n0 with data/certify_w_neg_finite.csv.  Writes review_neg_finite/rerun_<tag>.csv.  Does not touch project data.
Usage: python -P rerun_batch.py tag K0 r s   (r, s as fractions)"""
import csv
import sys
import time
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "scripts"))
from certify_neg_finite import certify_neg  # noqa: E402

DATA = HERE.parent / "data"


def main(tag, K0, r, s):
    rows = [x for x in csv.DictReader(open(DATA / "predict_v2025.csv")) if Fr(x["weight"]) <= Fr(-1, 2)]
    ref = {x["row"]: x for x in csv.DictReader(open(DATA / "certify_w_neg_finite.csv"))}
    out = []
    t0 = time.time()
    for i, x in enumerate(rows):
        try:
            n0, rep = certify_neg(x["row"], x["pattern"], K0=K0, r=r, sp=s, verbose=False)
            err = ""
        except Exception as ex:  # noqa: BLE001
            n0, rep, err = None, [], repr(ex)[:150]
        bad = [ln for ln in rep if "CONFLICT" in ln or "no exp" in ln or "N0=None" in ln]
        kreq_gt = [ln for ln in rep if "main k=" in ln and
                   int(ln.split("k needed in sum <= ")[1].split(")")[0]) >
                   max(int(v) for v in ln.split("main k=[")[1].split("]")[0].split(","))]
        out.append({"row": x["row"], "pattern": x["pattern"], "w": x["weight"], "n0": n0,
                    "ref_n0": ref[x["row"]]["n0"], "ref_note": ref[x["row"]]["note"],
                    "n_sub": sum(1 for ln in rep if "main k=" in ln), "n_kreq_gt_kmain": len(kreq_gt),
                    "bad": " | ".join(bad)[:200], "err": err})
        print(f"[{i + 1}/{len(rows)} {time.time() - t0:.0f}s] {x['row']:28s} n0={n0} ref={ref[x['row']]['n0']} "
              f"({ref[x['row']]['note']}) kreq>kmain:{len(kreq_gt)} {err}", flush=True)
    with open(HERE / f"rerun_{tag}.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]), Fr(sys.argv[3]), Fr(sys.argv[4]))
