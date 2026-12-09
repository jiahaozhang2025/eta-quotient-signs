"""Task B: independent check of the leaf certificates (Computation comp:cert, Theorem thm:cert).

For every row of repro/certificates/rows.csv (or a selection), from the paper's definitions only:
 1. principal terms (k, t, mu_t(k)) for k <= K0, rates, groups, K_{k,t}(n)        [etaq.py]
 2. for every class r mod P with s_r != 0: the listed leaves partition the class;
    on each leaf (H1) and (H2) hold, decided EXACTLY (cyclotomic) for vanishing, by balls for nonvanishing;
    sign(Lambda) = s_r; Lambda overlaps the listed ball; main group / k_req / counts compared with the file;
    in addition the refinement procedure of Sec. 5.2 is rerun and its leaves are compared with the file
 3. (H3); own rigorous bounds S_max / S'_max and B_max (eq. Bmaj, n1 = 400) and a rigorous LOWER bound of
    the true B_max (truncated definition); comparison with the listed values
 4. conditions (i)-(iv) of Lemma threshold at the listed N0, in ball arithmetic, with own error triples
    (T1)-(T4) of Prop. ineq; n0 = max ceil(N0 - alpha) compared with rows.csv; n0 <= 10000
 5. sanity (not a proof step): the inequality of Prop. ineq is tested against the exact a(n) for a few
    n in [n0, 10000] in every leaf.

Usage: python taskB_certificates.py [--workers 4] [--rows i,j,...] [--tag name]
Outputs: taskB_<tag>_rows.csv, taskB_<tag>_leaves.csv, taskB_<tag>.log
"""
import argparse
import csv
import math
import os
import sys
import time
import traceback
from fractions import Fraction as Fr
from math import gcd

from common import HERE, ROOT, low_priority

PREC = 200
MU_MIN_MODE = "all"


# ------------------------------------------------------------------ Bessel / weight constants
def make_consts(Q, r, s):
    from flint import arb, ctx
    from etaq import arb_q
    ctx.prec = PREC
    w = Q.w
    pi = arb.pi()
    ra, sa = arb_q(r), arb_q(s)
    out = {}
    # principal values over all g | L
    allmu = [mu for g in Q.divL for (j, mu, c) in Q.princ[g]]
    # mu_min: the paper says "the least principal mu_t(g) over all g | L"; MU_MIN_MODE = "all" reads this
    # literally (all principal j, also those with c_j = 0), "nonzero_c" takes only pairs with c_j != 0
    # (sufficient for the proof of Prop. ineq, since terms with c_t = 0 vanish identically).
    if MU_MIN_MODE == "all":
        mu_min = min(allmu)
    else:
        mu_min = min(mu for g in Q.divL for (j, mu, c) in Q.princ[g] if c != 0)
    out["mu_min_all"] = min(allmu)
    mu_max = max(allmu)
    out["mu_min"], out["mu_max"] = mu_min, mu_max
    y_min = 4 * pi * (arb_q(mu_min) * sa).sqrt()
    out["y_min"] = y_min

    def p_m(m, y):
        tot = arb(0)
        for j in range(m + 1):
            tot += arb(math.factorial(m + j)) / arb(math.factorial(j) * math.factorial(m - j)) * (2 * y) ** (-j)
        return tot

    def ell_nu(nu, x0):  # Lemma bessel (L), nu >= 1/2
        nu = arb_q(nu)
        sx = x0.sqrt()
        return (1 - 1 / (2 * sx)) ** (nu - arb(0.5)) * sx.gamma_lower(nu + arb(0.5), 1)

    if w >= Fr(3, 2):
        Cw = arb(1)
        ell = lambda x0: ell_nu(w - 1, x0)
    elif w == 1:
        Cw = pi / 2
        ell = lambda x0: (pi * (x0 / 2).sqrt()).erf()
    elif w == Fr(1, 2):
        Cw = arb(2)
        ell = lambda x0: arb(1)
    elif w <= 0 and w.denominator == 1:
        Cw = arb(1)
        ell = lambda x0: ell_nu(1 - w, x0)
    elif w < 0 and w.denominator == 2:
        m = int(Fr(1, 2) - w)
        Cw = 1 + 2 * (-2 * y_min).exp() * p_m(m, y_min)
        ell = lambda x0, m=m: ell_nu(1 - w, x0) - 2 * (-2 * x0).exp() * p_m(m, x0)
    else:
        raise ValueError(f"weight {w} not covered by Lemma besselall")
    out["Cw"], out["ell"] = Cw, ell
    out["f"] = lambda y: y.exp() / (2 * pi * y).sqrt()

    # Section 3.1 constants
    xi = r * s / (r * r + s * s)
    out["xi"] = xi
    if w < 0:
        a = -w
        ca = max(arb(1), arb(2) ** (arb_q(a) - 1))
        D0 = ca * ((arb_q(a) + 1).gamma() * (2 * pi * sa.sqrt()) ** (-arb_q(a)) + sa ** (arb_q(a) / 2))
        Z = (ra * ra / sa + sa) ** (arb_q(a) / 2)
        out["D0"], out["Z"] = D0, Z
    Sg, Bg_up, Bg_lo = {}, {}, {}
    n1 = 400
    for g in Q.divL:
        rho = Q.rho(g)
        tot = arb(0)
        for j, mu, c in Q.princ[g]:
            ex = (8 * pi * arb_q(mu) * ra / sa).exp() * ((2 * pi * ra).exp() - 1)
            if w >= 0:
                tot += abs(c) * (1 + ex)
            else:
                tot += abs(c) * (out["D0"] + out["Z"] * ex)
        Sg[g] = rho * tot
        # B(g): eq. (Bmaj) upper bound, and truncated-definition lower bound
        Dl = Q.Delta(g)
        prodM = arb(1)
        prodA = arb(1)
        for d, e in Q.e.items():
            gd = gcd(d, g)
            X = (-2 * pi * arb_q(xi) * gd * gd / d).exp()
            if e > 0:
                pr = arb(1)
                for i in range(1, n1 + 1):
                    pr *= 1 + X ** i
                Mv = (pr * (X ** (n1 + 1) / (1 - X)).exp()) ** e
            else:
                pr = arb(1)
                for i in range(1, n1 + 1):
                    pr *= 1 - X ** i
                Mv = ((X ** (n1 + 1) / ((1 - X) * (1 - X ** (n1 + 1)))).exp() / pr) ** (-e)
            prodM *= Mv
            from common import eta_power_series
            cs = eta_power_series(e, n1)
            A = arb(0)
            Xi = arb(1)
            for i in range(n1 + 1):
                A += abs(cs[i]) * Xi
                Xi *= X
            prodA *= A
        sub = arb(0)
        for j, mu, c in Q.princ[g]:
            Jt = Dl / 24 - mu
            assert Jt >= 0
            sub += abs(c) * (-2 * pi * arb_q(xi) * arb_q(Jt)).exp()
        pref = rho * (2 * pi * arb_q(xi) * arb_q(Dl / 24)).exp()
        Bg_up[g] = pref * (prodM - sub)
        Bg_lo[g] = pref * (prodA - sub)
    out["Sg"], out["Bg_up"], out["Bg_lo"] = Sg, Bg_up, Bg_lo

    def amax(vals):
        m = None
        for v in vals:
            m = v if m is None else m.max(v)
        return m

    out["Smax"] = amax(Sg.values())
    out["Bmax"] = amax(Bg_up.values())
    out["Bmax_lo"] = amax(Bg_lo.values())

    # Lemma JW: summands (c, a) of the bound for tau_w
    def c_w():
        return pi.sqrt() * arb_q((w - 1) / 2).gamma() / arb_q(w / 2).gamma()
    if w < 0:
        tau = [(2 * out["Z"], Fr(1))]
    elif w == 0:
        tau = [(arb(2), Fr(1))]
    elif 0 < w < 1:
        tau = [(2 * sa ** (-arb_q(w) / 2) / arb_q(1 - w), Fr(1)), (2 / arb_q(1 - w), 1 - w)]
    elif w == 1:
        tau = [(4 * sa ** arb(-0.5) * (2 * sa.sqrt() / ra).sqrt(), Fr(3, 2))]
    elif 1 < w < 2:
        tau = [(c_w() * ra ** arb_q(1 - w) * sa ** (-arb_q(2 - w) / 2) / arb_q(2 - w), Fr(1))]
    elif w == 2:
        tau = [(pi / ra, Fr(1)), (2 * pi * sa ** arb(-0.25) / ra, Fr(3, 2))]
    else:
        tau = [(c_w() * ra ** arb_q(1 - w) * (1 + 1 / arb_q(w - 2)), w - 1)]
    out["tau"] = tau
    if w >= 0:
        out["KP"] = out["Smax"] * arb(2) ** arb_q(w) * sa ** (-arb_q(w) / 2) / (2 * pi)
    else:
        out["KP"] = out["Smax"] / (2 * pi)
    out["KR"] = (2 * pi * ra).exp() * out["Bmax"]
    return out


# ------------------------------------------------------------------ refinement (Sec. 5.2), own run
def refine_all(Q, groups, P, r0):
    from etaq import Lambda_num, Lambda_exact_zero
    leaves = []
    errors = []

    def rec(M, rr, i):
        if i >= len(groups):
            leaves.append((M, rr, None))
            return
        rate2, G = groups[i]
        GL = [t for t in G if not t.vanishes_on(M, rr)]
        if not GL:
            rec(M, rr, i + 1)
            return
        M1 = M
        for t in GL:
            M1 = M1 * t.k // gcd(M1, t.k)
        for r1 in range(rr, M1, M):
            v = Lambda_num(G, r1)
            if not v.real.contains(0):
                leaves.append((M1, r1, rate2))
            elif Lambda_exact_zero(G, r1):
                rec(M1, r1, i + 1)
            else:
                errors.append((M1, r1, rate2))
    rec(P, r0, 0)
    return leaves, errors


# ------------------------------------------------------------------ per-row verification
def verify_row(args):
    rowd, leaves_listed, coeffs_needed, mode, prec = args
    global MU_MIN_MODE, PREC
    MU_MIN_MODE = mode
    PREC = prec
    low_priority()
    from flint import arb, acb, ctx
    from etaq import Quotient, Lambda_num, Lambda_exact_zero, Lambda_fresh, arb_q
    ctx.prec = PREC
    t0 = time.time()
    msgs = []
    sym = rowd["row"]
    try:
        K0 = int(rowd["K0"])
        Q = Quotient(sym, K0=K0)
        r, s = Fr(rowd["r"]), Fr(rowd["s"])
        pattern = rowd["pattern"]
        P = len(pattern)
        res = {"row": sym, "P": P}
        if Q.w != Fr(rowd["weight"]):
            msgs.append(f"weight mismatch {Q.w} vs {rowd['weight']}")
        if Q.alpha != Fr(rowd["alpha"]):
            msgs.append(f"alpha mismatch {Q.alpha} vs {rowd['alpha']}")
        C = make_consts(Q, r, s)
        pi = arb.pi()
        sa = arb_q(s)
        T = Q.terms()
        groups = Q.groups()
        g_index = {rate2: i for i, (rate2, G) in enumerate(groups)}
        res["nT"], res["ngroups"] = len(T), len(groups)
        # compare constants with the file
        listed_S = arb(rowd["S_max_upper"])
        listed_B = arb(rowd["B_max_upper"])
        res["my_Smax"] = C["Smax"].str(8, radius=False)
        res["my_Bmax_up"] = C["Bmax"].str(8, radius=False)
        res["my_Bmax_lo"] = C["Bmax_lo"].str(8, radius=False)
        res["my_Cw"] = C["Cw"].str(8, radius=False)
        if not C["Smax"].overlaps(listed_S):
            msgs.append(f"S_max differs: mine {C['Smax'].str(10)} listed {rowd['S_max_upper']}")
        if not C["Bmax"].overlaps(listed_B):
            msgs.append(f"B_max(Bmaj) differs: mine {C['Bmax'].str(10)} listed {rowd['B_max_upper']}")
        if listed_B < C["Bmax_lo"]:
            msgs.append(f"ERROR listed B_max {rowd['B_max_upper']} below rigorous lower bound {C['Bmax_lo'].str(10)}")
        if listed_S < C["Smax"]:
            msgs.append(f"ERROR listed S_max {rowd['S_max_upper']} below exact value {C['Smax'].str(10)}")
        if not C["Cw"].overlaps(arb(rowd["C_w"])):
            msgs.append(f"C_w differs: mine {C['Cw'].str(10)} listed {rowd['C_w']}")

        # ---------------- own refinement and partition check
        by_class = {}
        for lf in leaves_listed:
            by_class.setdefault(int(lf["residue"]), []).append(lf)
        mine_all = {}
        for rr in range(P):
            sr = pattern[rr]
            lst = by_class.get(rr, [])
            if sr == "0":
                if lst:
                    msgs.append(f"class {rr} has s_r = 0 but listed leaves")
                continue
            if not lst:
                msgs.append(f"ERROR class {rr} (s_r={sr}) has no listed leaves")
                continue
            # partition
            Ms = [int(lf["M"]) for lf in lst]
            Lc = 1
            for m in Ms:
                Lc = Lc * m // gcd(Lc, m)
            for lf in lst:
                M, r2 = int(lf["M"]), int(lf["r2"])
                if M % P or r2 % P != rr or not (0 <= r2 < M):
                    msgs.append(f"ERROR leaf {M},{r2} not inside class {rr} mod {P}")
            for x in range(rr, Lc, P):
                cnt = sum(1 for lf in lst if (x - int(lf["r2"])) % int(lf["M"]) == 0)
                if cnt != 1:
                    msgs.append(f"ERROR partition: class {rr}, residue {x} mod {Lc} covered {cnt} times")
                    break
            mine, errs = refine_all(Q, groups, P, rr)
            if errs:
                msgs.append(f"own refinement: undecided/nonzero-error at {errs}")
            mine_all[rr] = mine
            listed_set = sorted((int(lf["M"]), int(lf["r2"]), Fr(lf["rate_sq"])) for lf in lst)
            mine_set = sorted(mine, key=lambda x: (x[0], x[1]))
            if [(a, b, c) for a, b, c in mine_set] != listed_set:
                msgs.append(f"own refinement differs on class {rr}: mine {mine_set} listed {listed_set}")
        res["own_refine_leaves"] = sum(len(v) for v in mine_all.values())

        # ---------------- per-leaf checks
        leaf_out = []
        n0_mine = None
        for lf in leaves_listed:
            M, r2 = int(lf["M"]), int(lf["r2"])
            rr = int(lf["residue"])
            sr = pattern[rr]
            rate2 = Fr(lf["rate_sq"])
            L = {"row": sym, "residue": rr, "M": M, "r2": r2}
            lm = []
            if rate2 not in g_index:
                lm.append("ERROR main rate not a group rate")
                leaf_out.append({**L, "ok": False, "msgs": "; ".join(lm)})
                continue
            gi = g_index[rate2]
            G = groups[gi][1]
            R2 = rate2
            Ra = arb_q(R2).sqrt()
            GL = [t for t in G if not t.vanishes_on(M, r2)]
            listed_terms = sorted(lf["main_terms"].split(";"))
            if sorted(t.label() for t in GL) == listed_terms:
                L["main_terms_match"] = "G_L"
            elif sorted(t.label() for t in G) == listed_terms:
                L["main_terms_match"] = "G"
            else:
                L["main_terms_match"] = "NO"
                lm.append(f"main terms differ: G_L={[t.label() for t in GL]} G={[t.label() for t in G]} "
                          f"listed={listed_terms}")
            # (H1)
            H1 = all(M % t.k == 0 for t in GL) and len(GL) > 0
            Lam = Lambda_num(G, r2)
            if not Lam.imag.contains(0):
                lm.append("ERROR Lambda not real")
            Lr = Lam.real
            nonzero = not Lr.contains(0)
            sign = "+" if Lr > 0 else ("-" if Lr < 0 else "?")
            H1 = H1 and nonzero
            if sign != sr:
                lm.append(f"ERROR sign(Lambda)={sign} but s_r={sr}")
            if not Lr.overlaps(arb(lf["Lambda_mid"])):
                lm.append(f"Lambda differs: mine {Lr.str(12)} listed {lf['Lambda_mid']}")
            L["Lambda"] = Lr.str(12, radius=False)
            # (H2)
            H2 = True
            n_faster = gi
            n_faster_nonempty = 0
            comb = 0
            kreq = max(t.k for t in G)
            for gj in range(gi):
                Gp = groups[gj][1]
                GpL = [t for t in Gp if not t.vanishes_on(M, r2)]
                if not GpL:
                    continue
                n_faster_nonempty += 1
                comb = 1
                kreq = max(kreq, max(t.k for t in GpL))
                if not all(M % t.k == 0 for t in GpL):
                    H2 = False
                    lm.append(f"ERROR (H2) divisibility fails for group {gj}")
                elif not Lambda_exact_zero(Gp, r2):
                    H2 = False
                    lm.append(f"ERROR (H2) Lambda of faster group {gj} not exactly 0")
            if not H1:
                lm.append("ERROR (H1) fails")
            # (H3): exact rational comparison mu < (K0+1)^2 R^2 for every principal mu
            H3 = C["mu_max"] < (K0 + 1) ** 2 * R2
            if not H3:
                lm.append("ERROR (H3) fails")
            L["H1"], L["H2"], L["H3"] = H1, H2, H3
            L["n_faster_groups"] = n_faster
            L["n_faster_nonempty"] = n_faster_nonempty
            L["kreq"] = kreq
            L["kmain"] = max(t.k for t in G)
            L["kmainL"] = max(t.k for t in GL) if GL else 0
            if str(kreq) != lf["k_req"]:
                lm.append(f"k_req differs: mine {kreq} listed {lf['k_req']}")
            # file columns faster_groups / faster_cancel_as_combination: record for comparison
            L["file_faster_groups"] = lf["faster_groups"]
            L["file_comb"] = lf["faster_cancel_as_combination"]
            # ---------------- error triples
            absL = abs(Lr)
            Cw = C["Cw"]
            trip = []
            for t in T:
                if t.rate2 >= R2:
                    continue
                if t.vanishes_on(M, r2):
                    continue
                lam = (arb_q(t.rate2) / arb_q(R2)).sqrt()
                Kmax = t.Kmax_on(M, r2)
                A = t.weight_factor() * Kmax * Cw / absL * lam ** arb(-0.5)
                trip.append(("T1", A, Fr(0), 1 - lam))
            for g in Q.divL:
                rho = Q.rho(g)
                for j, mu, c in Q.princ[g]:
                    if c == 0:
                        continue
                    lam = arb_q(mu).sqrt() / ((K0 + 1) * Ra)
                    c1 = 2 * pi * rho * abs(c) * arb_q(mu) ** arb_q(Q.nu / 2) * Cw / (4 * pi * Ra * absL * sa.sqrt())
                    ymu = 4 * pi * (arb_q(mu) * sa).sqrt()
                    trip.append(("T2", c1 * lam ** arb(-0.5), Fr(1), 1 - lam))
                    trip.append(("T2", c1 * (2 * pi).sqrt() * C["f"](ymu), Fr(3, 2), arb(1)))

            def Pi(Cc, a):
                return (Cc * (2 * pi).sqrt() * (4 * pi * Ra) ** (-arb_q(a)) / absL, a + Fr(1, 2), arb(1))
            KP = C["KP"]
            trip.append(("T3",) + Pi(KP / sa, Fr(1)))
            trip.append(("T3",) + Pi(KP / sa.sqrt(), Fr(0)))
            for cc, a in C["tau"]:
                trip.append(("T4",) + Pi(C["KR"] * cc, a))
            L["n_err_terms"] = len(trip)
            if str(len(trip)) != lf["n_error_terms"]:
                lm.append(f"n_error_terms differs: mine {len(trip)} listed {lf['n_error_terms']}")
            # ---------------- conditions (i)-(iv) at the listed N0
            N0 = Fr(lf["N0"])
            ci = N0 >= s * kreq * kreq
            x0 = 4 * pi * Ra * arb_q(N0).sqrt()
            cii = bool(x0 >= 1)
            for name, A, b, beta in trip:
                if not (beta > 0):
                    cii = False
                    lm.append(f"beta not > 0 in {name}")
                elif b != 0 and not (x0 >= arb_q(b) / beta):
                    cii = False
            ell = C["ell"](x0)
            ciii = bool(ell > 0)
            Phi = arb(0)
            for name, A, b, beta in trip:
                Phi += A * x0 ** arb_q(b) * (-beta * x0).exp()
            civ = bool(Phi < ell)
            ratio = Phi / ell
            L["N0"] = int(N0) if N0.denominator == 1 else str(N0)
            L["Phi_over_ell"] = ratio.str(6, radius=False)
            L["file_Phi_over_ell"] = lf["Phi_over_ell_at_N0_upper"]
            L["i"], L["ii"], L["iii"], L["iv"] = ci, cii, ciii, civ
            for nm, v in (("(i)", ci), ("(ii)", cii), ("(iii)", ciii), ("(iv)", civ)):
                if not v:
                    lm.append(f"ERROR condition {nm} fails at N0={lf['N0']} (Phi/ell={ratio.str(6)})")
            n0_leaf = math.ceil(N0 - Q.alpha)
            n0_mine = n0_leaf if n0_mine is None else max(n0_mine, n0_leaf)
            L["n0_leaf"] = n0_leaf
            # ---------------- sanity: Prop. ineq against exact a(n) (not a proof step)
            if coeffs_needed is not None:
                a_ser = coeffs_needed
                bad = 0
                tested = 0
                cand = [n for n in range(r2, 10001, M) if n >= n0_leaf]
                pick = sorted(set(cand[:2] + cand[len(cand) // 2: len(cand) // 2 + 1] + cand[-2:]))
                indet = 0
                for n in pick:
                    # Phi(x) at the working precision, then enough bits to resolve |a(n) - main| vs. the bound
                    x200 = 4 * pi * Ra * arb_q(n + Q.alpha).sqrt()
                    Ph200 = arb(0)
                    for name, A, b, beta in trip:
                        Ph200 += A * x200 ** arb_q(b) * (-beta * x200).exp()
                    need = int(-float(Ph200.log().mid()) / math.log(2)) + 160
                    old = ctx.prec
                    ctx.prec = max(PREC, need)
                    try:
                        pih = arb.pi()
                        nuh = arb_q(Q.nu / 2)
                        Nn = arb_q(n + Q.alpha)
                        Rh = arb_q(R2).sqrt()
                        x = 4 * pih * Rh * Nn.sqrt()
                        Lh = Lambda_fresh(G, n).real
                        Iv = x.bessel_i(arb_q(Q.w - 1))
                        main = Nn ** (-nuh) * Lh * Iv
                        Phx = arb(0)
                        for name, A, b, beta in trip:
                            Phx += A * x ** arb_q(b) * (-beta * x).exp()
                        rhs = Nn ** (-nuh) * abs(Lh) * (x.exp() / (2 * pih * x).sqrt()) * Phx
                        lhs = abs(arb(a_ser[n]) - main)
                        tested += 1
                        if lhs > rhs:
                            bad += 1
                            lm.append(f"SANITY VIOLATION of Prop.ineq at n={n}: lhs {lhs.str(5)} rhs {rhs.str(5)}")
                        elif not (lhs <= rhs):
                            indet += 1
                            lm.append(f"SANITY undecided at n={n} (prec {ctx.prec}): lhs {lhs.str(25)} rhs {rhs.str(25)} "
                                      f"rhs-lhs {(rhs - lhs).str(5)}")
                    finally:
                        ctx.prec = old
                L["sanity_tested"] = tested
                L["sanity_bad"] = bad
                L["sanity_undecided"] = indet
            L["ok"] = (H1 and H2 and H3 and ci and cii and ciii and civ and sign == sr)
            L["msgs"] = "; ".join(lm)
            leaf_out.append(L)
        res["n_leaves"] = len(leaf_out)
        res["n0_mine"] = n0_mine
        res["n0_file"] = int(rowd["n0"])
        if n0_mine != int(rowd["n0"]):
            msgs.append(f"n0 differs: mine {n0_mine} listed {rowd['n0']}")
        if n0_mine is None or n0_mine > 10000:
            msgs.append("ERROR n0 > 10000 or missing")
        if str(len(leaf_out)) != rowd["subclasses"]:
            msgs.append(f"number of leaves {len(leaf_out)} vs listed {rowd['subclasses']}")
        res["leaves_ok"] = sum(1 for L in leaf_out if L["ok"])
        res["row_ok"] = (res["leaves_ok"] == len(leaf_out) and not any(m.startswith("ERROR") for m in msgs)
                         and all(not L["msgs"].startswith("ERROR") and "ERROR" not in L["msgs"] for L in leaf_out))
        res["msgs"] = "; ".join(msgs)
        res["time"] = round(time.time() - t0, 1)
        return res, leaf_out
    except Exception:
        return {"row": sym, "row_ok": False, "msgs": "EXCEPTION " + traceback.format_exc().replace("\n", " | ")}, []


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--rows", default="")
    ap.add_argument("--tag", default="all")
    ap.add_argument("--no-sanity", action="store_true")
    ap.add_argument("--mu-min", default="all", choices=["all", "nonzero_c"])
    ap.add_argument("--prec", type=int, default=200)
    args = ap.parse_args()
    global MU_MIN_MODE, PREC
    PREC = args.prec
    MU_MIN_MODE = args.mu_min
    low_priority()
    cdir = os.path.join(ROOT, "repro", "certificates")
    rows = list(csv.DictReader(open(os.path.join(cdir, "rows.csv"))))
    subs = list(csv.DictReader(open(os.path.join(cdir, "subclasses.csv"))))
    by_row = {}
    for sb in subs:
        by_row.setdefault(sb["row"], []).append(sb)
    if args.rows:
        sel = set()
        for part in args.rows.split(","):
            if "-" in part:
                a, b = part.split("-")
                sel.update(range(int(a), int(b) + 1))
            else:
                sel.add(int(part))
        rows = [rw for i, rw in enumerate(rows) if i in sel]
    jobs = []
    if not args.no_sanity:
        sys.path.insert(0, HERE)
        from taskA_exact_signs import series_F
        from common import parse_row
    for rw in rows:
        co = None
        if not args.no_sanity:
            co = series_F(parse_row(rw["row"]), 10000)
        jobs.append((rw, by_row.get(rw["row"], []), co, MU_MIN_MODE, PREC))
    logp = os.path.join(HERE, f"taskB_{args.tag}.log")
    log = open(logp, "w")

    def say(x):
        print(x)
        log.write(x + "\n")
        log.flush()

    say(f"Task B: {len(jobs)} rows, workers={args.workers}, prec={PREC}, mu_min mode={MU_MIN_MODE}")
    t0 = time.time()
    results = []
    leaves = []
    if args.workers > 1:
        import multiprocessing as mp
        with mp.Pool(args.workers, initializer=low_priority) as pool:
            for res, lo in pool.imap_unordered(verify_row, jobs):
                results.append(res)
                leaves.extend(lo)
                say(f"{'OK ' if res.get('row_ok') else 'BAD'} {res['row']:28s} leaves {res.get('leaves_ok')}/"
                    f"{res.get('n_leaves')} n0 mine {res.get('n0_mine')} file {res.get('n0_file')} "
                    f"t={res.get('time')}s {res.get('msgs','')}")
    else:
        for job in jobs:
            res, lo = verify_row(job)
            results.append(res)
            leaves.extend(lo)
            say(f"{'OK ' if res.get('row_ok') else 'BAD'} {res['row']:28s} leaves {res.get('leaves_ok')}/"
                f"{res.get('n_leaves')} n0 mine {res.get('n0_mine')} file {res.get('n0_file')} "
                f"t={res.get('time')}s {res.get('msgs','')}")
    say(f"rows ok: {sum(1 for r in results if r.get('row_ok'))}/{len(results)}; leaves ok: "
        f"{sum(1 for L in leaves if L.get('ok'))}/{len(leaves)}; time {time.time()-t0:.0f}s")
    for name, data in (("rows", results), ("leaves", leaves)):
        keys = []
        for d in data:
            for k in d:
                if k not in keys:
                    keys.append(k)
        with open(os.path.join(HERE, f"taskB_{args.tag}_{name}.csv"), "w", newline="") as fh:
            wr = csv.DictWriter(fh, fieldnames=keys)
            wr.writeheader()
            for d in data:
                wr.writerow(d)


if __name__ == "__main__":
    main()
