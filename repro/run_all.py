"""Rerun every computation of the paper and compare the new outputs with the recorded ones.

The driver copies the programs (scripts/, review_neg_finite/exact_crt.py, repro/dump_certificates.py) and the input
data into a fresh work directory repro/rerun/<timestamp>/, runs each step there at idle priority, and compares each
output with the recorded file in data/ (or repro/certificates/). Timings are removed from logs before comparing.
It prints PASS or FAIL per step and a final line "RESULT: PASS" or "RESULT: FAIL"; the summary is also written to
<work dir>/summary.txt. Nothing outside the work directory is modified.

Usage:
  python -P repro/run_all.py              full run (about 38 minutes; see README.md)
  python -P repro/run_all.py --quick      a subset of steps (about 7 minutes)
  python -P repro/run_all.py --steps zero,holo_identity
  options: --workers N (parallel chunks of the exact check, default 4), --list
"""
import argparse
import csv
import re
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
REC = ROOT / "data"
IDLE = 0x00000040 if sys.platform == "win32" else 0  # IDLE_PRIORITY_CLASS

INPUTS = [  # data files that are inputs, not outputs, of the computations
    "rows_pdf_v2025.txt", "headers_pdf_v2025.txt", "rows_pdf_v1.txt", "predict_v2025.csv", "open_v2025.csv",
    "pattern_provenance.csv",
]
SCRIPTS = [
    "signs.py", "zuckerman.py", "certify.py", "certify_pos.py", "certify_neg_finite.py", "batch_certify.py",
    "batch_certify_pos.py", "batch_certify_neg_finite.py", "zero_proof.py", "batch_zero.py", "holo_identity.py",
    "holo_row144.py", "holo_row144_data.py", "exact_crt_all.py", "verify_indep.py", "verify_indep_all.py",
    "exact_check_ext.py", "v1_removed.py", "check_signs.py", "discover.py", "batch_discover.py",
]
CHUNKS = [(1, 90), (91, 180), (181, 270), (271, 360), (361, 447)]


def norm(text):
    """Remove timings and machine-dependent noise from a log."""
    out = []
    for line in text.replace("\r\n", "\n").split("\n"):
        line = re.sub(r"\[(\d+/\d+) \d+s\]", r"[\1]", line)
        line = re.sub(r"^\[\d+s\] ", "", line)
        line = re.sub(r"\s*\(\d+(\.\d+)?\s*s\)", "", line)
        line = re.sub(r"\s*\(\d+(\.\d+)?s\)", "", line)
        if re.fullmatch(r"\s*\d+/\d+\s+\d+s\s*", line):  # progress lines of batch_discover.py
            continue
        line = re.sub(r"; largest time per quotient \(s\): [\d.]+", "", line)
        line = line.rstrip()
        if line:
            out.append(line)
    return out


def run(cmd, cwd, log=None, timeout=None):
    t0 = time.time()
    with open(log, "w", encoding="utf-8") if log else open(Path(cwd) / "_stdout.txt", "w", encoding="utf-8") as f:
        p = subprocess.run([sys.executable, "-P", "-X", "utf8"] + cmd, cwd=cwd, stdout=f, stderr=subprocess.STDOUT,
                           creationflags=IDLE, timeout=timeout)
    return p.returncode, time.time() - t0


def same_file(new, old):
    a = Path(new).read_text(encoding="utf-8").replace("\r\n", "\n").strip()
    b = Path(old).read_text(encoding="utf-8").replace("\r\n", "\n").strip()
    return a == b


def same_rows(new, old, drop=("seconds",)):
    """Compare two CSV files as sets of rows, ignoring the order of the rows and the columns in `drop`."""
    def rows(path):
        with open(path, encoding="utf-8") as f:
            return sorted(tuple((k, v) for k, v in r.items() if k not in drop) for r in csv.DictReader(f))
    return rows(new) == rows(old)


def same_log(new, old, keep=None):
    a = norm(Path(new).read_text(encoding="utf-8"))
    b = norm(Path(old).read_text(encoding="utf-8"))
    if keep:
        a, b = [x for x in a if keep(x)], [x for x in b if keep(x)]
    return a == b


# ------------------------------------------------------------------ steps
def step_signs(W, args):
    rc, t = run(["signs.py", "10000", "v2025"], W / "scripts", W / "data" / "signs.log")
    ok = rc == 0 and same_file(W / "data" / "rows_v2025_10000.csv", REC / "rows_v2025_10000.csv")
    if not ok:
        return ok, t, "data/rows_v2025_10000.csv"
    rc, t2 = run(["check_signs.py", "10000"], W / "scripts")
    ok = rc == 0 and same_log(W / "data" / "check_signs_10000.log", REC / "check_signs_10000.log")
    return ok, t + t2, "data/rows_v2025_10000.csv, data/check_signs_10000.log"


def step_zero(W, args):
    rc, t = run(["batch_zero.py"], W / "scripts", W / "data" / "zero_proofs.log")
    ok = rc == 0 and same_file(W / "data" / "zero_proofs.csv", REC / "zero_proofs.csv") and \
        same_log(W / "data" / "zero_proofs.log", REC / "zero_proofs.log")
    return ok, t, "data/zero_proofs.csv, .log"


def step_cert_pos(W, args):
    rc, t = run(["batch_certify_pos.py"], W / "scripts", W / "data" / "certify_w_pos.log")
    ok = rc == 0 and same_file(W / "data" / "certify_w_pos.csv", REC / "certify_w_pos.csv") and \
        same_log(W / "data" / "certify_w_pos.log", REC / "certify_w_pos.log")
    return ok, t, "data/certify_w_pos.csv, .log"


def step_cert_neg(W, args):
    rc, t = run(["batch_certify_neg_finite.py"], W / "scripts", W / "data" / "certify_w_neg_finite.log")
    ok = rc == 0 and same_file(W / "data" / "certify_w_neg_finite.csv", REC / "certify_w_neg_finite.csv") and \
        same_log(W / "data" / "certify_w_neg_finite.log", REC / "certify_w_neg_finite.log")
    return ok, t, "data/certify_w_neg_finite.csv, .log"


def step_holo_cert(W, args):
    log = W / "data" / "certify_pos_holo_rows.log"
    t = 0
    parts = []
    for row, r, s in (("1^5 2^2 3^-3", "1/4", "1"), ("1^2 2^1 3^-2 4^2", "1/8", "1/2")):
        rc, dt = run(["certify_pos.py", row, "+-0+-0", "60", r, s], W / "scripts", W / "data" / "_holo_tmp.log")
        t += dt
        if rc:
            return False, t, "certify_pos.py failed"
        parts.append((W / "data" / "_holo_tmp.log").read_text(encoding="utf-8"))
    log.write_text("".join(parts), encoding="utf-8")
    ok = same_log(log, REC / "certify_pos_holo_rows.log")
    return ok, t, "data/certify_pos_holo_rows.log"


def step_holo_identity(W, args):
    rc, t = run(["holo_identity.py"], W / "scripts", W / "data" / "holo_identity.log")
    ok = rc == 0 and same_log(W / "data" / "holo_identity.log", REC / "holo_identity.log")
    return ok, t, "data/holo_identity.log"


def step_row144(W, args):
    rc, t = run(["holo_row144.py"], W / "scripts", W / "data" / "holo_row144.log")
    ok = rc == 0 and same_log(W / "data" / "holo_row144.log", REC / "holo_row144.log")
    return ok, t, "data/holo_row144.log"


def step_row144_data(W, args):
    rc, t = run(["holo_row144_data.py"], W / "scripts")
    ok = rc == 0 and same_log(W / "data" / "holo_row144_components.log", REC / "holo_row144_components.log")
    return ok, t, "data/holo_row144_components.log"


def step_exact_crt(W, args):
    t0 = time.time()

    def one(ch):
        return run(["exact_crt_all.py", "10000", str(ch[0]), str(ch[1])], W / "scripts",
                   W / "data" / f"_crt_{ch[0]}.out")[0]
    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        rcs = list(ex.map(one, CHUNKS))
    if any(rcs):
        return False, time.time() - t0, "exact_crt_all.py failed"
    new, old = [], []
    for a, b in CHUNKS:
        text = (W / "data" / f"exact_crt_all_{a}_{b}.log").read_text(encoding="utf-8")
        if f"TOTAL violations: 0 (rows {a}..{b}" not in text:
            return False, time.time() - t0, f"violations in rows {a}..{b}"
        new += [x for x in norm(text) if x.startswith("[")]
    for f in sorted(REC.glob("exact_crt_all_*.log")):
        old += [x for x in norm(f.read_text(encoding="utf-8")) if x.startswith("[")]
    ok = sorted(new) == sorted(old) and len(new) == 447
    return ok, time.time() - t0, "data/exact_crt_all_*.log (per-row lines)"


def step_verify_indep(W, args):
    rc, t = run(["verify_indep_all.py", "1000"], W / "scripts")
    ok = rc == 0 and same_log(W / "data" / "verify_indep_1000.log", REC / "verify_indep_1000.log")
    return ok, t, "data/verify_indep_1000.log"


def step_exact_ext(W, args):
    rc, t = run(["exact_check_ext.py", "1^3 2^2 3^-6 4^-9 5^-5", "+--+--++--++", "32768"], W / "scripts",
                W / "data" / "exact_check_ext.log")
    ok = rc == 0 and same_log(W / "data" / "exact_check_ext.log", REC / "exact_check_ext.log")
    return ok, t, "data/exact_check_ext.log"


def step_dump(W, args):
    out = W / "certificates"
    rc, t = run(["dump_certificates.py", "--out", str(out), "--data", str(W / "data")], W / "repro",
                W / "certificates_dump.log")
    ok = rc == 0 and "RESULT: PASS" in (W / "certificates_dump.log").read_text(encoding="utf-8") and \
        same_file(out / "rows.csv", ROOT / "repro" / "certificates" / "rows.csv") and \
        same_file(out / "subclasses.csv", ROOT / "repro" / "certificates" / "subclasses.csv")
    return ok, t, "repro/certificates/rows.csv, subclasses.csv"


def step_v1(W, args):
    rc, t = run(["v1_removed.py", "20000"], W / "scripts", W / "data" / "v1_removed.log")
    ok = rc == 0 and same_file(W / "data" / "v1_removed.csv", REC / "v1_removed.csv") and \
        same_log(W / "data" / "v1_removed.log", REC / "v1_removed.log")
    return ok, t, "data/v1_removed.csv, .log"


def step_discover(W, args):
    # the rows are processed in parallel and written in the order they finish: compare the CSV as a set of rows
    rc, t = run(["batch_discover.py", "table"], W / "scripts", W / "data" / "discover_table.log")
    ok = rc == 0 and same_rows(W / "data" / "discover_table.csv", REC / "discover_table.csv") and \
        same_log(W / "data" / "discover_table.log", REC / "discover_table.log")
    return ok, t, "data/discover_table.csv, .log"


def step_census(W, args):
    rc, t = run(["batch_discover.py", "census", "8"], W / "scripts", W / "data" / "census_S8.log")
    ok = rc == 0 and same_rows(W / "data" / "census_S8.csv", REC / "census_S8.csv") and \
        same_log(W / "data" / "census_S8.log", REC / "census_S8.log")
    if not ok:
        return ok, t, "data/census_S8.csv, .log"
    rc, t2 = run(["batch_discover.py", "census", "8", "--summary"], W / "scripts", W / "data" / "census_S8_summary.log")
    ok = rc == 0 and same_log(W / "data" / "census_S8_summary.log", REC / "census_S8_summary.log") and \
        same_rows(W / "data" / "census_S8_unlisted_periodic.csv", REC / "census_S8_unlisted_periodic.csv")
    return ok, t + t2, "data/census_S8.csv, .log, census_S8_summary.log, census_S8_unlisted_periodic.csv"


STEPS = [  # (name, function, in --quick, what it supports in the paper)
    ("signs", step_signs, True, "Comp. comp:exact (a): the exact sign check used by the proofs"),
    ("zero", step_zero, True, "Comp. comp:zero, Prop. prop:zero"),
    ("cert_pos", step_cert_pos, True, "Comp. comp:cert (w >= 0), Thm. thm:cert"),
    ("cert_neg", step_cert_neg, False, "Comp. comp:cert (w < 0), Thm. thm:cert"),
    ("holo_cert", step_holo_cert, True, "Comp. comp:cert (two rows of Sec. 7)"),
    ("holo_identity", step_holo_identity, True, "Comps. comp:holo1, comp:holo2"),
    ("row144", step_row144, False, "Comp. comp:row144, Thm. thm:row144"),
    ("row144_data", step_row144_data, False, "Comp. comp:row144, Table tab:row144"),
    ("exact_crt", step_exact_crt, False, "Comp. comp:exact (b), cross-check"),
    ("verify_indep", step_verify_indep, True, "Comp. comp:exact (c), cross-check"),
    ("exact_ext", step_exact_ext, False, "Comp. comp:exact (extra check)"),
    ("dump", step_dump, False, "Comp. comp:cert (per-leaf certificates)"),
    ("v1", step_v1, False, "Comp. comp:v1, Prop. prop:v1"),
    ("discover", step_discover, True, "Comp. comp:discover, Prop. prop:discover"),
    ("census", step_census, False, "Comp. comp:discover, census of Sec. sec:census"),
]


def prepare():
    W = ROOT / "repro" / "rerun" / time.strftime("%Y%m%d-%H%M%S")
    (W / "scripts").mkdir(parents=True)
    (W / "data").mkdir()
    (W / "review_neg_finite").mkdir()
    (W / "repro").mkdir()
    for s in SCRIPTS:
        shutil.copy2(ROOT / "scripts" / s, W / "scripts" / s)
    shutil.copy2(ROOT / "review_neg_finite" / "exact_crt.py", W / "review_neg_finite" / "exact_crt.py")
    shutil.copy2(ROOT / "repro" / "dump_certificates.py", W / "repro" / "dump_certificates.py")
    shutil.copy2(ROOT / "table_html.txt", W / "table_html.txt")
    for f in INPUTS:
        shutil.copy2(REC / f, W / "data" / f)
    return W


def versions():
    import platform
    out = [f"python {platform.python_version()}"]
    for mod in ("flint", "mpmath", "numpy"):
        try:
            m = __import__(mod)
            out.append(f"{mod} {getattr(m, '__version__', '?')}")
        except ImportError:
            out.append(f"{mod} missing")
    try:
        import flint
        out.append(f"FLINT {flint.__FLINT_VERSION__}")
    except Exception:  # noqa: BLE001
        pass
    return ", ".join(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--steps", default="")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--list", action="store_true")
    args = ap.parse_args()
    if args.list:
        for name, _, q, what in STEPS:
            print(f"{name:14s} {'quick' if q else '     '}  {what}")
        return
    want = set(args.steps.split(",")) if args.steps else None
    steps = [s for s in STEPS if (want is None or s[0] in want) and (not args.quick or s[2])]
    # order matters: 'signs' regenerates rows_v2025_10000.csv, which the batch drivers read; zero_proofs.csv is read
    # by the certificate drivers. If a step is skipped, the recorded file is used as input instead.
    W = prepare()
    names = [s[0] for s in steps]
    if "signs" not in names:
        shutil.copy2(REC / "rows_v2025_10000.csv", W / "data" / "rows_v2025_10000.csv")
    if "zero" not in names:
        shutil.copy2(REC / "zero_proofs.csv", W / "data" / "zero_proofs.csv")
    if "v1" not in names:  # read by batch_discover.py
        shutil.copy2(REC / "v1_removed.csv", W / "data" / "v1_removed.csv")
    lines = [f"work directory: {W}", f"versions: {versions()}"]
    print("\n".join(lines), flush=True)
    allok = True
    for name, fn, _, what in steps:
        try:
            ok, t, out = fn(W, args)
        except Exception as ex:  # noqa: BLE001
            ok, t, out = False, 0, f"error: {ex!r}"
        allok &= ok
        line = f"{name:14s} {'PASS' if ok else 'FAIL'}  {t:7.0f}s  {out}   [{what}]"
        print(line, flush=True)
        lines.append(line)
    lines.append(f"RESULT: {'PASS' if allok else 'FAIL'}")
    print(lines[-1], flush=True)
    (W / "summary.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
