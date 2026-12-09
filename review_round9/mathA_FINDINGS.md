# Round 9, reader A: mathematics of Sections 1-6

Fresh reader (subagent), 2026-12-08. Read s1_intro ... s6_zero as a referee, re-derived the main chain, and ran
numerical checks with its own scripts (now in `readers_scripts/readA/`: check_cusp.py, check_dissection.py, check_bessel_jw.py,
lneg.py, ex12.py, row1.py, etamult.py). No project file modified by the reader. Dispositions are in
proofs/review_findings.md, "# Review 9".

## Bottom line (reader's)

No mathematical error in Sections 2-6. Main chain checked: Prop cusp -> Thm dissection -> Lemmas besselall, JW ->
Prop ineq -> Lemma threshold -> Thm criterion / Thm cert, plus refinement, the dichotomy, Prop zero / subexp. The
error terms E_P, E_R and (T1)-(T4) are complete (every principal term with k <= Q is accounted for exactly once;
c_t = 0 handled consistently). Minor revision: one overclaim in the abstract, one inaccurate sentence in the intro's
method description, a TODO visible in the PDF, a probably wrong remark on Apostol's normalisation, one small formal
gap, notation clashes.

## Findings

1. **Overclaim (abstract).** "finds the eventual sign pattern ... whenever no residue class is of polynomial growth
   without vanishing identically" is not proved (rem:dichotomy, rem:open(1)); discovery mode can also stop at cut
   leaves, "too fine", "?" or U (13 U quotients in the census). Use the wording of Section 1 or rem:open(2).
2. **Inaccurate (intro, Method).** "In many rows the fastest terms cancel exactly on some residue classes, and this
   is what makes the sign pattern periodic with a period larger than one." Periodicity also comes from the dependence
   of K_{k,t}(n) on n mod k: rows 1, 6, 11 (1^-1 2^4 3^-3 4^1, 1^4 3^-3, 1^3 2^-2 3^-3) have period 3 from the
   fastest term alone (k = 3), no cancellation (checked with code). comp:cert: 2237 of 3168 leaves use the fastest
   group. Say cancellation is needed on some classes in 304 of the 441 rows and lets slower terms with other moduli
   dominate; soften "which is the main source of periodic sign patterns" in Related work.
3. **Overclaim (intro, Method).** "On each residue class n = r (mod P) the coefficients either vanish identically, or
   grow polynomially, or grow like exp(4 pi R sqrt N)": in general this is the open in-between question; for the rows
   it is true per leaf, but a split class (M > P) may contain leaves with different rates. Say "for the rows of Table
   A.1, each residue class, after refinement where necessary, ...".
4. **Placeholder.** "[TODO: repository URL and Zenodo DOI, once created]" is visible in the PDF (as are the author
   and "Draft of" placeholders). Blocking for submission.
5. **Probably wrong.** s2_cusps after eq:T: "This is [Apostol, Thm 5.1], whose variable z is kz in our notation."
   Eq. (T) as printed holds numerically (1e-30, six (h,k), complex z, q = e^{2 pi i (h + i z)/k}); from memory,
   Apostol's Thm 5.1 uses x = exp(2 pi i h/k - 2 pi z/k), the same z. Check the book; remove or correct.
6. **Small gap.** thm:dichotomy last sentence: "A leaf without a main group ... is such a class by Lemma refine(b)"
   but lem:refine(b) is stated for leaves with a main group G (groups faster than G). Its proof applies verbatim to
   every group at a leaf without main group; state it (e.g. a part (c)).
7. **Unclear.** lem:translates: "For c<0 replace gamma by -gamma, which acts in the same way": -gamma is not in
   Gamma' (-I not in Gamma'). What is used: -gamma in Gamma_0(M) with a = d = -1 (mod Q'), so (-gamma)_j = -gamma_j
   is integral and eq:etamult applies (zero_proof.py does this). The remark "(using s(-x,y) = -s(x,y))" belongs to
   deriving eq:etamult from Apostol's s(-d,c), not to the ratio.
8. **Inaccurate.** Abstract and Section 1 (~line 100): "12896 quotients with d <= 5 and sum |e_d| <= 8" needs
   gcd{d: e_d != 0} = 1 (13072 without it).
9. **Notation clashes.** r, s dissection parameters vs residue r, Dedekind sum s(h,k), sign s_r; nu = 1-w vs generic
   Bessel order (lem:bessel); eta growth parameter (prop:subexp, rem:dichotomy) vs Dedekind eta; Delta(k) vs
   Delta(d tau) and matrix entry d in the proof of prop:zero; Phi cyclotomic polynomial / error sum (lem:threshold) /
   product (lem:valence); K Kloosterman, Bessel, weight. Rename at least the dissection parameters and the
   lem:bessel order.
10. **Unclear.** lem:besselall: "For each half-integer w" vs the row "w<0 half-integral": define the two terms.
11. **Unclear.** thm:dissection: "|E| <= E_P + E_R, where E_P <= ..., E_R <= ...": E_P, E_R never defined.
12. **Unclear.** thm:informal omits that the combined amplitude must be constant on the class (k | M in (H1)/(H2))
    and that K_0 must be large enough for (H3).
13. **Minor rigour / wording.** lem:schlaefli: "the series converges uniformly on H" is on an unbounded contour;
    dominated convergence via |t^{-w} e^t| in L^1(H) is the justification. (H3) is over all principal mu including
    c_t = 0; harmless, and equivalent to sqrt(mu*) < (K_0+1) R since t = 0 has c_0 = 1; say so (the code checks only
    terms with c != 0). thm:criterion says "(H1) and (H2) can be decided exactly"; (H3) can too. lem:vertical cites
    the branch convention of lem:valence, which comes later.
14. **AI paragraph.** Accurate; does not say whether any human other than the author checked the proofs. Low.

Side notes outside scope: rem:jyz "29 of them" should be 28; BDSV dated J. Number Theory 290 (2027).

## Checked and found correct (reader's list, condensed)

- Section 2: prop:cusp algebra (numerically, 3 quotients x 6 cusps); lem:principal (a), (b) incl. realness;
  rem:ligozat.
- Section 3: lem:farey; lem:schlaefli incl. non-positive integer w; lem:rays (both cases); lem:Bmaj; thm:dissection
  (orientation, 1/(ik), Hankel deformation, main-term constant, counting); lem:JW (all seven cases analytically;
  numerically for 10 weights x 4 (r,s) x 4 N, max ratio 0.986).
- Numerical check of thm:dissection: |a(n) - main| <= E_P + E_R with the paper's constants for 9 quotients with
  w in {-1, -1/2, 0, 1/2, 1, 3/2, 2, 5/2}, n = 30, 150, 400.
- Section 4: (U), (L), monotonicity of l_nu; cases w = 1, 1/2, integral w <= 0, half-integral w < 0 (DLMF 10.27.2,
  10.49.12); numerically for w from -9/2 to 7/2; choice of y_min.
- Section 5: eq:groupsum, eq:Lambdaexact; lem:cyclo; refinement and lem:refine; prop:ineq (case split, (T1)-(T4));
  lem:threshold; thm:criterion (a), (b); cor:periodic; thm:dichotomy (a), (b) and last sentence (modulo 6);
  cor:lower; rem:dichotomy.
- Section 5 code: certify_pos.py and certify_neg_finite.py implement (T1)-(T4), k_req, (H3), C_w, y_min, l, B_max;
  rows 1 and 11 rerun: n_0 = 84 and 71 as in the table; threshold statistics (199/173, medians 292/470, maxima
  6454/6626).
- Intro example: rates sqrt(151/5760), sqrt(113/4320); amplitude ratios 1.4964, 1.8356; crossovers near 32200 and
  73000.
- Section 6: eq:Gr; integrality of gamma_j; chi_j formula and homomorphism property; eq:etamult (5 matrices);
  lem:schreier index formula; all 22 indices of tab:groups; lem:vertical, eq:Clambda, lem:valence, prop:zero,
  prop:subexp (a), (b), the converse paragraph; tab:groups vs zero_proofs.csv (50/29, largest bounds 60/384);
  zero_proof.py matches the text.

## Not checked (reader's list)

Transcription of Table A.1; full rerun of the 441 certificates and 79 zero proofs (and the leaf counts
3168/931/90/23); census numbers and Sections 7-10; literature claims (Chern, Sussman Prop 3.1, Padhi, BBHK, BHHK
Section 5, JYZ); exact theorem numbers in Apostol (Thm 5.1, 3.4), Watson 6.22, Serre VII Thm 3 (from memory only);
Arb/python-flint themselves; cusp-count column of tab:groups (4 entries spot-checked).
