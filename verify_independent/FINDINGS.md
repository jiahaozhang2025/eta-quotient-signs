# Independent checker: findings (2026-12-08)

Written by a fresh agent that read only the paper and wrote its own programs (see README.md in this folder). The
agent could not write this file, so its final report was saved here by the main session, unedited apart from this
header. Fixes are recorded in `../proofs/review_findings.md` (Review 8).

## Bottom line
No error in the mathematics of §§2–6 and no error in the certificate files. One definition is underspecified and,
read literally, invalidates the listed certificate of one row; the row's theorem is not affected (F1).

| task | covered | result |
|---|---|---|
| A: exact signs, n ≤ 10000 | all 447 rows | no violations; largest \|a(n)\| has 190 digits (matches the paper) |
| B: leaf certificates | all 443 rows of `rows.csv`, all 3168 leaves | everything checks if μ_min is taken over principal terms with c_t ≠ 0 (what the certificates do); under the literal reading, row `1^7 2^-7 3^-10 4^-2 5^3` (6 leaves) fails condition (iv) at the listed N0 |
| C: vanishing classes (§6) | 79 of 79 rows with a 0 in the pattern | all pass: 78 with its own group search, 1 with the paper's group (2880, 24) |

## What was checked
- **A** (`taskA_exact_signs.py`): pentagonal series and Euler's recurrence for p(n) in Python integers, then truncated
  `fmpz_poly` products; the identity F·∏(q^d;q^d)^{−e_d} = 1 + O(q^10001) for every row; no sign violation.
- **B** (`etaq.py`, `taskB_certificates.py`), from the definitions only: μ_j, c_j, ρ_k, h_d', Θ, Dedekind sums by
  definition, K_{k,t}(n) as balls; T for k ≤ 60; the groups; exact zero tests in Q(ζ_N) with √m via ζ_8 and Gauss
  sums. Leaves partition every class with s_r ≠ 0; its own rerun of the refinement reproduces the listed leaves
  exactly. (H1), (H2), (H3) (exact rational inequality, stronger form including c = 0 terms), k_req. S_max/S'_max and
  B_max (n1 = 400) its own, overlapping the listed balls; listed B_max never below its rigorous lower bound. Error
  triples (T1)–(T4) its own; error-term count equals `n_error_terms` on all 3168 leaves; (i)–(iv) hold at the listed
  N0 in 200-bit Arb; Φ/ℓ equals the listed value to the printed digits (largest 0.999993); n0 equals `rows.csv` in all
  443 rows (max 6626 ≤ 10000). Paper statistics reproduced exactly: main group not the fastest 931 leaves / 304 rows;
  cancellation only as a combination 90 / 36; k_req larger than every modulus of the main group 23 / 6; 3162
  classes; split classes in 2 rows; (r,s) counts 429/12/1/1; thresholds w<0 median 292 max 6454, w≥0 median 470 max
  6626, JYZ max 1385, §7 rows 172 and 141. Sanity tests (not proof steps): Prop. ineq against exact a(n), 15840
  (leaf, n) pairs, no violation; cusp expansion of Prop. 2.1 against mpmath, relative error ≤ 2.3e-25.
- **C** (`taskC_zero_classes.py`): group search; coset count = κ; Schreier generators in Γ'; χ_j = 1 on them; C_λ = 0
  exactly at every non-∞ cusp (13646 + 2078 tests); coefficients up to max(0, wκ/12) vanish. Control: nonzero classes
  show nonzero C_λ, except in the holomorphic row `1^4 2^2 4^-2`, as expected. Its groups reproduce Table tab:groups
  line by line.

## Findings
**F1. Underspecified, and it matters (end of §4: μ_min, y_min, C_w for half-integral w < 0).** The text says "μ_min
is the least principal μ_t(g) over all g | L"; the certificates use the least μ among principal pairs with
c_t ≠ 0. The readings differ in 3 rows:

| row | C_w, literal reading | C_w, listed |
|---|---|---|
| `1^7 2^-7 3^-10 4^-2 5^3` (w = −9/2) | 980.02 | 1.0815452 |
| `1^1 3^-1 4^1 5^-4` | 1.0244 | 1.0044 |
| `1^5 2^-5 3^-6 5^1` | 1.1084 | 1.0058 |

In the first row the least principal μ is 1/180 (j = (0,0,1,0,2), g = 4) with c_j = 0; the listed C_w corresponds to
μ = 13/180 (c = 65). Under the literal reading (iv) fails at the listed N0 on all 6 leaves of that row (Φ/ℓ = 18.8,
2.13, 9.40, 18.8, 4.56, 1.62); the other two rows still pass. The c_t ≠ 0 reading is mathematically sufficient (terms
with c_t = 0 vanish identically, T requires c_t ≠ 0, the (T2) coefficient c1 is proportional to |c|), so the
certificate is valid. Even under the literal reading the least N0 that works gives n0 = 362 instead of 214, still
< 10^4 (`taskB_literal_rescue.log`). Fix: "least μ_t(g) with t principal and c_t ≠ 0".

**F2. Underspecified, immaterial: "each principal pair (μ, c)" in (T2) and Lemma principal(a)** — per index j or per
distinct μ, and whether c = 0 counts. The certificates use one pair per j with c_j ≠ 0. Both conventions give valid
bounds.

**F3. Underspecified, cosmetic: certificate columns are not documented in the paper.** Inferred and confirmed on all
3168 leaves: `main_terms` lists G_L (main-group terms not vanishing on the leaf); `j=` is the digits j_d concatenated
(largest digit 2); `k_main_max` is the largest k in the whole group G; `faster_groups` counts all faster groups;
`faster_cancel_as_combination` = 1 iff some faster group has terms not vanishing on the leaf; `N0` is a value of
N = n + α; `S_max_upper` holds S'_max when w < 0; `Lambda_rad` is the radius of the Λ ball.

**F4. Underspecified, immaterial: (H3) "every principal value μ"** — same question about c = 0; the stronger form
holds on every leaf.

**F5. Underspecified, immaterial: tie-breaking in the group search of Comp. zero ("ordered by index").** Any group
that passes suffices; its search reproduced Table tab:groups exactly.

**F6. Observation, no change needed.** Prop. ineq is essentially sharp in places: for `1^-1 2^5 3^-4 4^3`, class 2 mod
3, n = 9995 and 9998, |a(n) − main term| agrees with the bound to about 43 digits (a single slower term with
|K(n)| = K^max, and I_{1/2} = f(1 − e^{−2y})). 200 bits could not decide these two sanity cases; at 600 bits the
inequality holds (`taskB_row12_prec600*`).

**F7. Not checked / out of scope.** Transcription of Table A.1 (used `predict_v2025.csv` as given); §7 and Prop./Comp.
v1 (for the two §7 rows only their certificates for n ≢ 2 mod 3); cited results taken as given (Apostol's Thm 5.1
also checked numerically); §§2–6 re-derived by hand, not formally; listed N0 not minimized; shared dependency on
python-flint/Arb/FLINT (partly mitigated by the inverse-product identity, Dedekind sums two ways, the mpmath cusp
check and the exact-coefficient sanity test); for `1^1 2^1 3^-2 4^-2 5^1`, groups of index between 20000 and 55296
were not tried before (2880, 24) (not needed by the proof).

## Reproduce (from inside this folder; idle priority, at most 4 workers)
- `python taskA_exact_signs.py 10000` (about 4.5 min)
- `python taskB_certificates.py --workers 4 --tag nonzeroc --mu-min nonzero_c` and `--tag literal --mu-min all`
  (about 1–3 min each); `python taskB_summary.py <tag>`
- `python taskC_zero_classes.py --maxindex 20000 --tag all` (about 6.5 min)
- `python taskC_zero_classes.py --rows "1^1 2^1 3^-2 4^-2 5^1" --group 2880,24 --tag row2880` (about 8 min)

`taskC_all_table.txt` marks the (2880, 24) line as "differs" only because that row was checked in the separate run.
