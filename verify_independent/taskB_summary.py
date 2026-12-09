"""Summarize the Task B outputs and compare with the statements of Computation comp:cert and Sec. 5.5.
Usage: python taskB_summary.py <tag>      (reads taskB_<tag>_rows.csv / _leaves.csv; writes taskB_<tag>_summary.txt)"""
import csv
import os
import statistics
import sys
from collections import Counter
from fractions import Fraction as Fr

from common import HERE, ROOT


def main():
    tag = sys.argv[1] if len(sys.argv) > 1 else "nonzeroc"
    L = list(csv.DictReader(open(os.path.join(HERE, f"taskB_{tag}_leaves.csv"))))
    R = list(csv.DictReader(open(os.path.join(HERE, f"taskB_{tag}_rows.csv"))))
    cert = {r["row"]: r for r in csv.DictReader(open(os.path.join(ROOT, "repro", "certificates", "rows.csv")))}
    out = []
    p = out.append
    p(f"Task B summary ({tag})")
    p(f"rows: {len(R)}; rows ok: {sum(r['row_ok'] == 'True' for r in R)}")
    p(f"leaves: {len(L)}; leaves ok: {sum(l['ok'] == 'True' for l in L)}")
    p(f"H1,H2,H3 all true on {sum(l['H1'] == l['H2'] == l['H3'] == 'True' for l in L)} leaves")
    p(f"conditions (i)-(iv) all true on {sum(l['i'] == l['ii'] == l['iii'] == l['iv'] == 'True' for l in L)} leaves")
    p(f"listed main_terms equal to the terms of the main group not vanishing on the leaf (G_L): "
      f"{sum(l['main_terms_match'] == 'G_L' for l in L)}")
    p(f"own refinement reproduces the listed leaves (count) in "
      f"{sum(r['own_refine_leaves'] == r['n_leaves'] for r in R)} rows (set equality is checked per class; "
      f"differences would appear in the row messages)")
    p(f"n0 equal to rows.csv: {sum(r['n0_mine'] == r['n0_file'] for r in R)}; max n0 = "
      f"{max(int(r['n0_mine']) for r in R)}")
    p(f"faster_groups column = number of groups faster than the main group: "
      f"{sum(l['n_faster_groups'] == l['file_faster_groups'] for l in L)}")
    p(f"faster_cancel_as_combination column = [some faster group has terms not vanishing on the leaf]: "
      f"{sum((int(l['n_faster_nonempty']) > 0) == (l['file_comb'] == '1') for l in L)}")
    nf = [l for l in L if int(l["n_faster_groups"]) > 0]
    p(f"main group not the fastest: {len(nf)} leaves in {len(set(l['row'] for l in nf))} rows (paper: 931 in 304)")
    cb = [l for l in L if int(l["n_faster_nonempty"]) > 0]
    p(f"faster group cancels only as a combination: {len(cb)} leaves in {len(set(l['row'] for l in cb))} rows "
      f"(paper: 90 in 36)")
    kk = [l for l in L if int(l["kreq"]) > int(l["kmain"])]
    p(f"k_req larger than every modulus of the main group: {len(kk)} leaves in {len(set(l['row'] for l in kk))} rows "
      f"(paper: 23 in 6)")
    cls = Counter((l["row"], l["residue"]) for l in L)
    p(f"classes with s_r != 0: {len(cls)} (paper: 3162); split classes: {sum(v > 1 for v in cls.values())} in rows "
      f"{sorted(set(k[0] for k, v in cls.items() if v > 1))}")
    st = sum(int(l.get("sanity_tested") or 0) for l in L)
    sb = sum(int(l.get("sanity_bad") or 0) for l in L)
    su = sum(int(l.get("sanity_undecided") or 0) for l in L)
    p(f"sanity test of Prop. ineq against exact a(n): {st} (leaf, n) pairs, violations {sb}, undecided {su}")
    # thresholds by group
    neg = [int(r["n0_mine"]) for r in R if cert[r["row"]]["status"] == "open" and Fr(cert[r["row"]]["weight"]) < 0]
    pos = [int(r["n0_mine"]) for r in R if cert[r["row"]]["status"] == "open" and Fr(cert[r["row"]]["weight"]) >= 0]
    jyz = [int(r["n0_mine"]) for r in R if cert[r["row"]]["status"] == "proved (JYZ)"]
    sec7 = [(r["row"], int(r["n0_mine"])) for r in R if "Sec" in cert[r["row"]]["status"]]
    p(f"open rows, w<0: {len(neg)} rows, median n0 {statistics.median(neg)}, max {max(neg)} (paper: 199, 292, 6454)")
    p(f"open rows, w>=0: {len(pos)} rows, median n0 {statistics.median(pos)}, max {max(pos)} (paper: 173, 470, 6626)")
    p(f"JYZ rows: {len(jyz)} rows, max n0 {max(jyz)} (paper: 69, 1385)")
    p(f"Sec. 7 rows: {sec7} (paper: 172 and 141)")
    p(f"(r,s) pairs: {Counter((cert[r['row']]['r'], cert[r['row']]['s']) for r in R)}")
    # Phi/ell comparison
    diffs = []
    for l in L:
        a = float(l["Phi_over_ell"])
        b = float(l["file_Phi_over_ell"].strip("[]").split("+/-")[0])
        diffs.append(abs(a - b))
    p(f"max |Phi/ell (mine) - Phi/ell (file)| over leaves: {max(diffs):.3g}")
    p(f"max Phi/ell (mine) at listed N0: {max(float(l['Phi_over_ell']) for l in L)}")
    msgs = Counter()
    for r in R:
        for m in r["msgs"].split("; "):
            if m:
                msgs[m] += 1
    p("row messages:")
    for m, c in msgs.items():
        p(f"  {c} x {m}")
    lm = Counter()
    for l in L:
        for m in l["msgs"].split("; "):
            if m:
                lm[m[:90]] += 1
    p("leaf messages:")
    for m, c in lm.items():
        p(f"  {c} x {m}")
    txt = "\n".join(out)
    print(txt)
    open(os.path.join(HERE, f"taskB_{tag}_summary.txt"), "w").write(txt + "\n")


if __name__ == "__main__":
    main()
