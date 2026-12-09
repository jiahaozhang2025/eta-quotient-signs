# Independent verification of the eta-quotient sign-pattern certificates

Second, independent implementation written only from the paper text (`writeup/paper.tex`, `writeup/sec/s1`–`s9`,
mainly Sections 2–6 and 8) and the certificate files `repro/certificates/rows.csv` and `subclasses.csv`.
The list of 447 rows and their patterns comes from `data/predict_v2025.csv`. None of the authors' programs,
logs, reviews or notes were read. Python 3.13.7, python-flint 0.9.0 (FLINT/Arb), mpmath 1.3.0 (sanity test only).
Every process runs at IDLE priority, with at most 4 worker processes.

Discrepancies, ambiguities and unchecked items are in `FINDINGS.md` (its text is also in the final report of this run).

## Bottom line

| task | what | covered | result |
|---|---|---|---|
| A | exact a(n), n ≤ 10000, sign = pattern | all 447 rows | no violation; largest \|a(n)\| has 190 digits |
| B | leaf certificates (Comp. comp:cert, Thm. thm:cert) | all 443 rows of `rows.csv`, all 3168 leaves | everything checks **with μ_min taken over principal pairs with c_t ≠ 0**; with the literal reading of §4 (all principal μ), one row (6 leaves) fails condition (iv) at the listed N0, see FINDINGS F1 |
| C | vanishing classes (Prop. prop:zero, Comp. comp:zero) | 79 of 79 rows whose pattern contains a 0 (78 by my own group search, 1 with the group (2880,24) of Table tab:groups) | all checks pass; the groups found reproduce Table tab:groups line by line |

## Programs

* `common.py`: helpers (idle priority, row parsing, pentagonal series, Euler's recurrence for p(n),
  (x;x)^e by truncated binary powering in `fmpz_poly`).
* `taskA_exact_signs.py` (Task A). It computes a(n) exactly for 0 ≤ n ≤ 10000 for all 447 rows, as the
  truncated product of (q^d;q^d)^{e_d}. Each factor is a power of the pentagonal series (e > 0) or of the
  partition series (e < 0), over the integers. It checks sgn a(n) = s_{n mod P}. As an exactness check, it
  verifies that F · ∏(q^d;q^d)^{-e_d} = 1 + O(q^10001) for every row and that (q;q)·P(q) = 1.
  Run: `python taskA_exact_signs.py 10000` (≈ 4.5 min).
  Output: `taskA_exact_signs.log`, and `taskA_coeffs/signs_10000.csv` (the sign strings).
* `etaq.py`: the objects of §§2–5 from their definitions. These are Δ(k), μ_j(k), c_j, ρ_k, h_d', Θ_j,
  Dedekind sums (straight from the definition), φ_{h,t}(n), K_{k,t}(n) (Arb balls), the set T, the groups,
  and Λ_G(n). The exact tests are done in Q(ζ_N): integer polynomials are reduced modulo Φ_N, and √m is written
  with ζ_8 and quadratic Gauss sums, as in Lemma lem:cyclo. This covers K_{k,t}(n) = 0 and Λ_G(n) = 0.
  `python etaq.py` runs self-tests: Dedekind reciprocity, and the Gauss-sum square roots evaluated numerically.
* `sanity_cusp.py` (not a proof step) checks Prop. prop:cusp numerically with mpmath. It covers 5 rows, all h/k
  with k ≤ 12, and 2 points z each. Largest relative difference: 2.3e-25 (`sanity_cusp.log`).
* `taskB_certificates.py` (Task B). For each row of `rows.csv` it does the following.
  1. Builds T for k ≤ K0 = 60 and the groups.
  2. Checks that the listed leaves partition every class with s_r ≠ 0, and that no class with s_r = 0 has a leaf.
     It reruns the refinement procedure of §5.2 itself and compares its leaves with the listed ones
     (M, r2, main rate), class by class.
  3. On every leaf it checks the following.
     * (H1): every k in G_L divides M, and Λ is a ball that excludes 0, has sign s_r and overlaps the listed ball.
     * (H2): for every faster group, the terms with k ∤ M vanish on the leaf (exact test wherever the ball
       contains 0), and Λ_{G'}(r2) = 0 exactly in a cyclotomic field.
     * (H3), as an exact rational comparison, over all principal μ including those with c = 0.
     * k_req.
     * The error triples (T1)–(T4) of Prop. prop:ineq, built from its own S_max/S'_max (exact finite sum,
       ball) and B_max (eq. Bmaj with n1 = 400, ball). It also computes a rigorous *lower* bound for the
       true B_max (the truncated definition) and compares it with the listed value.
     * C_w, y_min and ℓ of Lemma lem:besselall.
     * Conditions (i)–(iv) of Lemma lem:threshold at the listed N0, in 200-bit ball arithmetic.
  4. Takes n0 = max ⌈N0 − α⌉ and compares it with `rows.csv`; checks n0 ≤ 10000.
  5. Sanity check (not a proof step): the inequality of Prop. prop:ineq,
     |a(n) − N^{-ν/2} Λ I_{w−1}(x)| ≤ N^{-ν/2}|Λ| f(x) Φ(x), is tested against the exact a(n). It uses 5 values
     of n in [n0, 10000] per leaf, in enough precision to resolve the difference.

  Option `--mu-min all|nonzero_c` selects the reading of μ_min (FINDINGS F1), and `--prec` sets the precision.
  Run: `python taskB_certificates.py --workers 4 --tag nonzeroc --mu-min nonzero_c` and
  `python taskB_certificates.py --workers 4 --tag literal --mu-min all` (≈ 1 min each after the series are built).
  Outputs: `taskB_<tag>.log`, `taskB_<tag>_rows.csv` and `taskB_<tag>_leaves.csv` (one line per leaf, with all
  checks, my values next to the file's values, and messages).
* `taskB_summary.py <tag>` produces `taskB_<tag>_summary.txt`: statistics, compared with the numbers stated in
  Comp. comp:cert and at the end of §5.5.
* `taskB_literal_rescue.py` finds, under the literal μ_min reading, the least N0 per leaf for the row that fails
  (`taskB_literal_rescue.log`).
* `taskB_row12_prec600*` is the rerun of row `1^-1 2^5 3^-4 4^3` at 600 bits. It resolves the 2 sanity-test
  cases that 200 bits could not decide (FINDINGS F6).
* `taskC_zero_classes.py` (Task C). For each row with a 0 in its pattern:
  1. Searches Γ0(M) ∩ Γ1(Q') in the paper's list, ordered by index (option `--group M,Q'` tests a single
     group). It enumerates the cosets by bottom rows mod M modulo U, checks that their number is κ, builds the
     Schreier generators and checks that they lie in Γ', and checks χ_j = 1 on all of them for 1 ≤ j < P, with
     exact Dedekind sums by reciprocity, cross-checked against the definition.
  2. Forms the cusp classes as the orbits under T and −I. For every class other than ∞ and every zero class r,
     it checks that all C_λ of eq. (Clambda) vanish exactly in a cyclotomic field.
  3. Checks a(n) = 0 for n ≡ r with n + α ≤ max(0, wκ/12).
  4. Control (mutation) test: for the first class with s_r ≠ 0, some C_λ must be nonzero. This holds in every
     row except the holomorphic row `1^4 2^2 4^-2`, where it is expected to fail.

  Run: `python taskC_zero_classes.py --maxindex 20000 --tag all` (≈ 6.5 min), and
  `python taskC_zero_classes.py --rows "1^1 2^1 3^-2 4^-2 5^1" --group 2880,24 --tag row2880`.
  Outputs: `taskC_<tag>.log` and `taskC_<tag>.csv`. `taskC_table.py` writes `taskC_all_table.txt`, which compares
  the groups with Table tab:groups.

## Results in detail

### Task A
All 447 rows, 0 ≤ n ≤ 10000: no sign violation, and the inverse-product identity holds for every row
(`taskA_exact_signs.log`).

### Task B (`taskB_nonzeroc_summary.txt`, `taskB_literal_summary.txt`)
* 443 rows and 3168 leaves. All leaves satisfy (H1), (H2), (H3), sign(Λ) = s_r, and the partition property.
  The 3162 classes with s_r ≠ 0 are covered. Split classes occur only in `1^-1 2^1 3^1 4^2 5^-2` and
  `1^-1 2^5 3^1 5^-3`.
* My own refinement run gives exactly the listed leaves in every class of every row.
* Λ overlaps the listed ball on every leaf. The listed main terms are exactly the terms of the main group that
  do not vanish on the leaf. `k_req` and `k_main_max` match on every leaf (k_main_max is the largest k in the
  whole main group). `faster_groups` and `faster_cancel_as_combination` match on every leaf.
* The statistics stated in Comp. comp:cert are all reproduced:
  * main group not the fastest: 931 leaves in 304 rows;
  * cancellation only as a combination: 90 leaves in 36 rows;
  * k_req larger than every modulus of the main group: 23 leaves in 6 rows;
  * (r,s) counts: 429 / 12 / 1 / 1;
  * thresholds: open rows with w < 0, median 292 and max 6454; open rows with w ≥ 0, median 470 and max 6626;
    JYZ rows, max 1385; §7 rows, 172 and 141.
* S_max, B_max and C_w overlap the listed balls in every row except 3 rows, where C_w differs (F1). The listed
  B_max is never below my rigorous lower bound of the true B_max.
* **With μ_min over pairs with c_t ≠ 0**: conditions (i)–(iv) hold at the listed N0 on all 3168 leaves. My Φ/ℓ
  at N0 equals the listed value on every leaf to the printed digits, and the largest is 0.999993. n0 equals
  `rows.csv` in all 443 rows, and max n0 = 6626 ≤ 10000.
* **With the literal reading (all principal μ)**: the same holds except for row `1^7 2^-7 3^-10 4^-2 5^3`. There
  C_w = 980.02 instead of 1.0815, and (iv) fails on its 6 leaves (Φ/ℓ between 1.6 and 18.8). The least N0 that
  works under this reading gives n0 = 362 instead of 214, still ≤ 10000.
* Sanity test of Prop. prop:ineq against the exact a(n): 15840 (leaf, n) pairs, no violation. Two pairs needed
  600 bits to be decided (F6).

### Task C (`taskC_all.log`, `taskC_all_table.txt`, `taskC_row2880.log`)
* 78 rows were done with the search limited to index ≤ 20000: all pass. That is 13646 C_λ tested, all exactly 0,
  and 228 coefficients checked to be 0.
* Row `1^1 2^1 3^-2 4^-2 5^1`: no group of index ≤ 20000 in the list passes step 1. It was checked separately
  with the group (M,Q') = (2880,24) of Table tab:groups (κ = 55296, 384 cusps). All three steps pass: χ_j is
  trivial on all 110592 Schreier generators, 2078 C_λ are exactly 0, and the bound is 0, so no coefficients
  needed checking. The run took 497 s (`taskC_row2880.log`). Groups of index between 20000 and 55296 were not
  tried, so I have not confirmed that (2880,24) is the *first* group in the list that passes. The proof does not
  need that.
* Together: **79 of 79 rows** with a 0 in the pattern pass Comp. comp:zero (1)–(3), and every row except the
  holomorphic `1^4 2^2 4^-2` passes the control test. My groups coincide with Table tab:groups in every line
  (M, Q', κ, cusps, number of rows of each kind, largest bound), with the line for (2880,24) coming from the
  separate run.
* The Sturm-type bounds are small: max(0, wκ/12) ≤ 384, so the coefficient checks use a(n) for n ≤ 384 only.
