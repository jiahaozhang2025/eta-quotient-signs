"""Run zero_proof.prove on every row whose pattern has a 0 (open rows and JYZ rows as controls).
Writes ../data/zero_proofs.csv."""
import csv
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from zero_proof import prove  # noqa: E402

DATA = Path(__file__).resolve().parent.parent / "data"


def main():
    prov = {r["row"]: r["pattern"] for r in csv.DictReader(open(DATA / "pattern_provenance.csv"))}
    rows = [r for r in csv.DictReader(open(DATA / "open_v2025.csv")) if "0" in r["pattern"]]
    out = []
    t0 = time.time()
    for i, r in enumerate(rows):
        assert prov[r["row"]] == r["pattern"]
        try:
            ok, info = prove(r["row"], r["pattern"], verbose=False)
            if ok:
                M, Q, mu, ncusp, rep = info
                verdict, note = "PROVED", f"Gamma0({M})&Gamma1({Q}) index {mu}, {ncusp} cusps"
            else:
                verdict, note = "NOT PROVED", str(info)[:400]
        except Exception as ex:  # noqa: BLE001
            verdict, note = "ERROR", repr(ex)[:300]
        out.append({"row": r["row"], "status": r["status"], "weight": r["weight"], "pattern": r["pattern"],
                    "zero_residues": " ".join(str(k) for k, ch in enumerate(r["pattern"]) if ch == "0"),
                    "verdict": verdict, "note": note})
        print(f"[{i + 1}/{len(rows)} {time.time() - t0:.0f}s] {r['status']:13s} {r['row']:26s} {r['pattern']:16s} "
              f"w={r['weight']:5s} {verdict} {note}", flush=True)
    with open(DATA / "zero_proofs.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    from collections import Counter
    print(Counter((o["status"], o["verdict"]) for o in out))


if __name__ == "__main__":
    main()
