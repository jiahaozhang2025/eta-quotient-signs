"""Predicted asymptotic sign pattern of each table row, from the circle-method main terms (zuckerman.py).

For each principal term (k, j) with mu > 0 the contribution to a(n) grows like exp(4 pi sqrt(mu n)/k), i.e. with
rate sqrt(mu)/k, times K_{k,j}(n), which depends on n mod k only.  For each residue r mod L
(L = lcm of the listed period and of all k involved), the sign of a(n) for large n = r (mod L) is the sign of the
highest-rate group of terms whose combined value (sum of (1/k) mu^((1-w)/2) K_{k,j}(r), tied terms share the same
Bessel factor) is nonzero; classes are refined recursively so that each term is evaluated at a residue mod its
own k (see predict()).  Classes where every principal term vanishes are marked '0?'.

This is a prediction (asymptotics), not a proof.  Double precision; |value| < 1e-9 * scale counts as zero.
Writes ../data/predict_v2025.csv and prints rows whose prediction disagrees with the listed pattern.
"""
import cmath
import csv
import sys
from fractions import Fraction as Fr
from math import gcd, lcm, pi, sqrt
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from zuckerman import dedekind_s, principal_terms  # noqa: E402

HERE = Path(__file__).resolve().parent.parent
DATA = HERE / "data"


def parse_row(s):
    return tuple((int(t.split("^")[0]), int(t.split("^")[1])) for t in s.split())


def term_table(row, kmax=60):
    """List of dicts: k, mu, js, rate, weightfactor, K[r] for r mod k (complex)."""
    w = Fr(sum(e for _, e in row), 2)
    out = []
    for k in range(1, kmax + 1):
        terms = principal_terms(row, k)
        if not terms:
            continue
        hs = []
        for h in range(k):
            if gcd(h, k) != 1:
                continue
            arg = Fr(0)
            realc = 1.0
            hp = []
            for d, e in row:
                g = gcd(d, k)
                hd, kd = (d * h // g) % (k // g), k // g
                arg += -e * dedekind_s(hd, kd)
                realc *= (d / g) ** (-e / 2)
                hdp = (-pow(hd, -1, kd)) % kd if kd > 1 else 0
                hp.append(Fr(hdp, kd))
            hs.append((h, arg, realc, hp))
        for mu, js, c in terms:
            K = []
            for r in range(k):
                tot = 0j
                for h, arg, realc, hp in hs:
                    ph = arg + 2 * sum(j * x for j, x in zip(js, hp)) - Fr(2 * r * h, k)
                    ph = ph % 2
                    tot += realc * cmath.exp(1j * pi * float(ph))
                K.append(c * tot)
            out.append({"k": k, "mu": mu, "js": js, "rate": sqrt(mu) / k,
                        "wf": (1 / k) * float(mu) ** ((1 - float(w)) / 2), "K": K})
    return out


def predict(row, P, max_mod=20000, min_rel_rate=0.25):
    """For each r mod P: the set of predicted asymptotic signs over the subclasses n = r (mod P).

    Recursive refinement: at each rate group (tied terms), the class n = r (mod M) is split mod
    M' = lcm(M, k's of the group); a subclass where the group's combined value is nonzero gets that sign,
    a subclass where it vanishes goes on to the next group.  Returns per r: dict sign -> example (M, r', who).
    '0?' = every principal term with k <= 60 and rate >= min_rel_rate * top rate vanishes on that subclass
    (slower terms are ignored: their large-k partners can cancel them, see notes); 'U' = modulus cap reached.
    """
    T = term_table(row)
    if not T:
        return None, T
    T.sort(key=lambda t: -t["rate"])
    groups = []
    for t in T:
        key = t["mu"] / (t["k"] ** 2)
        if groups and groups[-1][0] == key:
            groups[-1][1].append(t)
        else:
            groups.append((key, [t]))
    top = T[0]["rate"]
    groups = [g for g in groups if g[1][0]["rate"] >= min_rel_rate * top]

    def tol(t):
        return 1e-8 * sum(abs(x) for x in t["K"]) / len(t["K"]) * t["wf"] + 1e-300

    def vanishes_on(t, M, r):
        g = gcd(M, t["k"])
        th = tol(t)
        return all(abs(t["K"][s2].real) <= th for s2 in range(r % g, t["k"], g))

    res = []

    def decide(M, r, gi, acc):
        if gi == len(groups):
            acc.setdefault("0?", (M, r, ""))
            return
        ts = [t for t in groups[gi][1] if not vanishes_on(t, M, r)]
        if not ts:  # every term of this group vanishes on the class: no refinement needed
            decide(M, r, gi + 1, acc)
            return
        M2 = lcm(M, *[t["k"] for t in ts])
        if M2 > max_mod:
            acc.setdefault("U", (M, r, "cap"))
            return
        for r2 in range(r, M2, M):
            v = sum(t["wf"] * t["K"][r2 % t["k"]] for t in ts).real
            if abs(v) > sum(tol(t) for t in ts):
                sgn = "+" if v > 0 else "-"
                who = ",".join(f"k{t['k']}" + ("" if not any(t["js"]) else "j" + "".join(map(str, t["js"]))) for t in ts)
                acc.setdefault(sgn, (M2, r2, who))
            else:
                decide(M2, r2, gi + 1, acc)

    for r in range(P):
        acc = {}
        decide(P, r, 0, acc)
        res.append(acc)
    return res, T


def main():
    rows = list(csv.DictReader(open(DATA / "open_v2025.csv")))
    only = sys.argv[1:]  # optional: restrict to given rows
    out = []
    nbad = 0
    for o in rows:
        if only and o["row"] not in only:
            continue
        row = parse_row(o["row"])
        pat = o["pattern"]
        P = len(pat)
        res, T = predict(row, P)
        if res is None:
            out.append({**o, "pred": "", "agree": "no principal part", "issues": ""})
            print(f'{o["status"]:13s} {o["row"]:28s} {P}/{pat}: no principal part at any cusp')
            continue
        issues = []
        pred = []
        for r in range(P):
            acc = res[r]
            listed = pat[r]
            keys = set(acc)
            pred.append("".join(sorted(keys)))
            if listed == "0":
                if keys != {"0?"}:
                    issues.append(f"{r}:listed0/" + "/".join(f"{k}@{acc[k][1]}mod{acc[k][0]}({acc[k][2]})" for k in sorted(keys)))
            else:
                if keys != {listed}:
                    issues.append(f"{r}:listed{listed}/" + "/".join(f"{k}@{acc[k][1]}mod{acc[k][0]}({acc[k][2]})" for k in sorted(keys)))
        agree = "yes" if not issues else "NO"
        nbad += agree == "NO"
        out.append({**o, "pred": "|".join(pred), "agree": agree, "issues": " ".join(issues)})
        if issues:
            print(f'{o["status"]:13s} {o["row"]:28s} {P}/{pat:14s} w={o["weight"]:>5}: ' + " ".join(issues)[:400])
    if not only:
        with open(DATA / "predict_v2025.csv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(out[0]))
            w.writeheader()
            w.writerows(out)
    print(f"{len(out)} rows; prediction disagrees with listed pattern for {nbad}")


if __name__ == "__main__":
    main()
