# Review 6: weight ≤ −1/2 by the finite Farey dissection (`method_neg_finite.md`, `certify_neg_finite.py`), 2026-12-07

Adversarial referee report. No project file was modified. Scratch scripts and logs are in `review_neg_finite/`.

## Bottom line
**No GAP. Every PROVED verdict in `data/certify_w_neg_finite.csv` is justified.** That covers 198 open rows, the 26 JYZ
controls, and `1^3 2^2 3^-6 4^-9 5^-5`. That last row's n₀ = 15811 is covered by the exact check to 32768, which I
reproduced and also confirmed by a different method.

Findings:
- 0 GAP.
- 1 LATENT: a reporting bug in the batch note. It is not a soundness issue.
- 5 MINOR: bookkeeping, documentation, and the weakness of the numerical validation.

The derivations of §1–4 are correct, and the code matches them line by line. Inherited code has no hidden use of w ≥ 0.

One useful side result: with (r, s) = (1/2, 4), all 225 rows certify with max n₀ = 6454. So every row, the outlier
included, would fall inside the standard exact range n ≤ 10⁴ (MINOR 4).

## Findings

| # | Label | Where | Finding |
|---|---|---|---|
| 1 | LATENT | `scripts/batch_certify_neg_finite.py:50–54` | The `kreq>kmain` note compares the row-wide max of kreq with the row-wide max of the main k, so it never fires. In fact 23 subclasses in 6 rows have kreq > k_main. Example: `1^2 2^-6 3^-8 4^4`, n ≡ 0 (mod 6), main k = [2], kreq = 3. Others: `1^2 2^-6 3^-7 4^4` (4), `1^1 2^-4 3^-5 4^4` (2), `1^-3 2^10 3^-3 4^-8` (1), `1^7 2^-3 3^-3 4^-3` (6), `1^7 2^-3 3^-3 4^-2` (6). The CSV shows no note for any of them. The requirement itself is enforced (`certify_neg_finite.py:180–187` → `N0_for(kmain=kreq)`, `certify_pos.py:188`). It never binds: in these 23 subclasses N₀ ≥ 114, while s·kreq² ≤ 16 (`review_neg_finite/kreq_subclasses.log`). |
| 2 | MINOR | `data/certify_w_neg_finite.csv:193` | The verdict for `1^3 2^2 3^-6 4^-9 5^-5` is still "needs exact check to n0". The upgrade to PROVED appears only in `certified_rows.md` §A′ and `data/exact_check_ext.log`. Record it in the CSV, or rerun the row at (1/2, 4) (see #4). |
| 3 | MINOR | `proofs/method_neg_finite.md:91` | "Below N₀ … n ≤ 10⁴" is not true for the outlier row, whose exact range is 32768. `README.md` (Status, and the caveat "The 199 weight ≤ −1/2 rows rely on Zuckerman's formula") is not yet updated for §A′. |
| 4 | MINOR (looseness) | `certify_neg_finite.py:55–56, 130` | C_w comes from the smallest possible argument y_min = 4π√(μ_min s), but it is applied to every explicit term (a), whose arguments λ_t x are far larger. For the outlier at (1/2, 2), n ≡ 3 (mod 12), N₀ = 15808: a single (a) term uses 0.99994 of the error budget, with C_w = 15291, while (b), E_P and E_R are ≤ 1e−163 (`review_neg_finite/piece_share.log`). So n₀ does not depend on r (1/4, 1/2, 3/4 all give 15811) or on K₀ (30, 60, 100 all give 15811). With s = 4, y_min is larger, and n₀ = 6454 for that row. At (1/2, 4) all 225 rows certify with max n₀ = 6454 (`rerun_K60_r12_s4.csv`). This is not an error, only an easy way to avoid the 32768 extension. |
| 5 | MINOR | `method_neg_finite.md` §5, `scripts/validate_neg.py` | The validation cannot tell the Bessel orders apart. In every run, the sum with I_{1−w} also meets the bound. For example, `1^-1` at n = 20 gives \|a−S\| = 4.736e−2 with I_{w−1} and 4.659e−2 with I_{1−w}, against a bound of 2.0. For table rows the true error is 1e−9 to 1e−29 of the bound, because B_max is huge (3.4e32 for the outlier). So §5 is a sanity check of size only. The evidence for the order w − 1 is Lemma A (see OK 1) and `check_bessel_neg.py`, which does tell the orders apart (−0.9407 vs 0.0014 at w = −5/2). Suggest saying this in §5. |
| 6 | MINOR | `method_neg_finite.md:45` | "subtracts the K term whether or not sin(νπ) = (−1)^m is negative": correct, but it should say \|sin νπ\| = 1, which the upper bound also uses. For m even the subtraction is valid but loose. |

## What was checked (all OK)

**OK 1. Lemma A at negative w: the order is w − 1.**
- Termwise: e^{AB/t} = Σ (AB)^m t^{−m}/m!, and Hankel's (1/2πi)∫_H t^{−s}e^t dt = 1/Γ(s) holds for every s.
- So (1/2πi)∫_H t^{−w}e^{t+AB/t} dt = (AB)^{(1−w)/2} I_{w−1}(2√(AB)), where I_μ is defined by its series for every real μ.
  The substitution t = Az gives (A/B)^{(w−1)/2} I_{w−1}.
- Then (1/(ik))·2πi·(N/μ)^{(w−1)/2} = (2π/k)(μ/N)^{ν/2}. So the term is I_{w−1} = I_{−ν}, not I_ν.
- Reran `check_bessel_neg.py`: Schläfli to 3.95e−16; connection formula and K_{m+1/2} to 1.1e−36 for m ≤ 8. The rows
  need m ≤ 8 (w = −15/2 gives ν = 17/2).
- DLMF 10.49.12 with 10.47.9: k_n(z) = √(π/2z)K_{n+½}(z) = (π/2)e^{−z}Σ_k a_k(n+½)z^{−k−1}, with
  a_k = (n+k)!/(2^k k!(n−k)!). This rearranges to √(π/2y)e^{−y}P_m(y). ✓

**OK 2. Ray bound on L₂ (method_neg_finite.md:53–64).** Re-derived both pieces.
- x ≤ 0: |z| ≤ |x| + y₂ and |e^{B/z}| ≤ 1. The constant c_a comes from subadditivity (a ≤ 1) or convexity (a ≥ 1).
  ∫₀^∞(u^a + y₂^a)e^{−Au}du = Γ(a+1)A^{−a−1} + y₂^a/A.
- 0 < x ≤ x₀: Re(1/z) ≤ x₀/y₂² ≤ 4kρQ², so B·Re(1/z) ≤ 8πμr/s. Since Ax₀ = 2πr, ∫e^{Ax} = (e^{2πr}−1)/A.
- Sizes: A = 2πN/k ≥ 2πN/Q ≥ 2π√(sN), and A^{−a} decreases in A because a > 0. y₂ ≤ 1/(Q+1) < √(s/N).
  x₀ = kr/N ≤ r/√(sN).
- This gives (k/(2πN))N^{−a/2}D_t with exactly the D_t of line 64.
- Code: `D0` (line 70), `Zfac` (line 72), and S′(g) (line 84) agree term by term.
- Quadrature check (`ray_test.py`, 2814 cases: a ∈ {½, 1, 3/2, 2, 5/2, 9/2, 15/2}, 5 (r, s), N up to 3000, every
  k ∈ {1, 2, Q/2, Q}, y₂ ∈ {1/(2Q), 1/(Q+1)}): the ray integral is at most 0.924 of the bound. No violation.

**OK 3. E_P (line 69) and normalization.**
- Per (h, k, t), the error is ≤ ρ_k|c_t|·(1/k)·2·(k/(2πN))N^{−a/2}D_t = ρ_k|c_t|D_t N^{−a/2}/(πN).
- With φ(k) ≤ k and Σ_{k≤Q} k ≤ (N/s + √(N/s))/2, this gives S′_max/(2π)·X^{−a}(1/s + 1/(√s X)).
- Multiplying by X^{1+a} = X^ν gives (S′_max/2π)(X/s + 1/√s). This is `poly(KP/sp, 1)` and `poly(KP/sp.sqrt(), 0)`
  (lines 148–150).
- `poly(const, a)` maps const·X^a to const·√(2π)/|Λ|·X1^a·x^{a+½}e^{−x} (line 145). That is correct for main
  ≥ N^{−ν/2}|Λ|ℓe^x/√(2πx).

**OK 4. E_R (lines 72–76).**
- |z|² ≤ x₀² + (Q+1)^{−2} < (r²/s + s)/N.
- J(k) ≤ (y₁+y₂)·Z N^{−a/2} ≤ 2Z N^{−a/2}/(Q+1).
- |e^{Az}| = e^{2πr} on V, and |ψ| = ρ_k.
- Re(1/z) ≥ km is w-independent, re-derived.
- Σ_{k≤Q} J ≤ 2Z X^{−a}, and the normalized form is 2e^{2πr}B_max Z X (line 154).
- Arc quadrature: worst ratio 0.897.
- Every power of X and of s was rechecked: X^{−a} from N^{−a/2}, s^{−1} and s^{−1/2} from Q(Q+1), (2π√s)^{−a}, s^{a/2},
  Z. ✓

**OK 5. Independent recomputation** (`indep_bound.py`, 8 rows × 3 (r, s), 4 values of N per subclass).
- Principal terms were enumerated with my own series code, and ρ_g, D_t, S′_max and C_w were computed in mpmath.
- S′_max agrees with `rw.Smax` to 1e−45, and C_w with `rw.Cw` to 12 digits.
- Pieces (a), (b), E_P and E_R were computed in absolute terms with the exact Q, then divided by the main-term bound.
- Every code piece is ≥ the independent one. The ratio is ≤ 1, and equals 1 when Q = √(N/s) exactly.

**OK 6. Bessel bounds (method_neg_finite.md §1).**
- Upper bound: |I_{−ν}| ≤ I_ν + (2/π)K_ν ≤ f(y)(1 + 2e^{−2y}P_m(y)), where f(y) = e^y/√(2πy). P_m is a
  positive combination of y^{−j}, so e^{−2y}P_m(y) decreases, and C_w at y_min bounds every y ≥ y_min.
- y_min: every Farey term has k ≤ Q ≤ √(N/s), so y = 4π√(μN)/k ≥ 4π√(μs) ≥ 4π√(μ_min s).
  - μ_min over `self.tail` (classes g | L) equals the minimum over all k. I recomputed it independently for all 225
    rows and it agrees.
  - The (a) terms with Q < k ≤ K₀ may have arguments below y_min, so C_w f may not bound their Bessel factor there.
    That does not matter: those terms are not in the Farey sum, so their nonnegative bound only enlarges the error.
    ✓
  - (b) uses y ∈ [4π√(μs), λx]. ✓
- Integer w: I_{−n} = I_n, and (U) and (L) hold for ν ≥ 2. ✓
- Lower bound: I_{−ν} ≥ I_ν − (2/π)K_ν for either sign of sin νπ. ℓ_L increases (both factors increase for x₀ ≥ 1),
  and −2e^{−2x₀}P_m(x₀) increases, so ℓ increases as `N0_for` needs. `N0_for` also checks ℓ > 0.
- mpmath, 372 distinct (w, μ_min·s) cases over all rows and the 5 grid points (`check_bessel_bounds.log`):
  - max |I_{w−1}|/(C_w f) = 1.0⁻ (asymptotic sharpness, no excess);
  - max ℓ(x₀)/(I_{w−1}(x)/f(x)) = 0.955 for x ≥ x₀ ∈ {1, 2, 5, 20, 80};
  - ℓ is monotone on a 400-point grid.

**OK 7. No hidden use of w ≥ 0 in inherited code.**
- `RowNeg` calls `Row.__init__` directly, so the `w < 0` raise of `RowPos.__init__` and `f_bessel_upper_const` are
  never reached.
- It overrides `_prep_classes`, `ell` and `f_terms`.
- The inherited methods depend on w only through ν = 1 − w, which is correct for every w:
  - `RowPos._nonprincipal_bound` (m, majorants; w-free);
  - `RowPos.N0_for` (s, kmain, ell; w-free);
  - `Row.wf` = (2π/k)μ^{ν/2};
  - `Row.__init__` `exact_w` = k^{ν−1}ρ_k, with ν − 1 = a ≥ ½, half-integer handled by `rad *= k`;
  - `Row.subclasses`, `vanishes_on`, `group_zero` (tied terms share (μ/k²)^{ν/2} and the same argument 4πR√N for any
    order).
- `Row.f_terms`, `Row.ell` and `Row.N0_for` (the Zuckerman versions) are all overridden.

**OK 8. Batch logic.**
- PROVED requires all of the following:
  - every subclass of every nonzero residue gets an N₀, with no CONFLICT and no "no exponential term"
    (`certify_neg_finite.py:164–192`);
  - n₀ = ⌈N₀ − α⌉ ≤ 10001;
  - `check_patterns`: the printed pattern is among the exact matches for n ≤ 10⁴;
  - for the 50 rows with zeros, `zero_proofs.csv` says PROVED. I also checked that its zero-residue sets equal the
    '0' positions of each pattern (50/50).
- `zero_proof.py` imports only Dedekind sums, `principal_terms` and the cyclotomic tests: no Bessel, no
  Zuckerman sum.
- Section A′ of `certified_rows.md` matches the CSV for all 199 rows (pattern, weight, n₀, r, s).
- kreq is applied (finding 1).

**OK 9. Reruns** (`rerun_batch.py`, all 225 rows, K₀ = 60 unless stated):

| (r, s) | K₀ | certified | max n₀ | n₀ vs batch |
|---|---|---|---|---|
| (1/4, 1) | 30 / 60 / 100 | 225 / 225 / 225 | 28385 (outlier) | identical for all 224 rows that the batch certified at (1/4, 1) |
| (1/2, 2) | 60 | 225 | 15811 (outlier) | outlier identical |
| (1/8, 1/2) | 60 | 225 | 43780 (outlier) | — |
| (1/2, 1/2) | 60 | 225 | 43780 (outlier) | — |
| (1/2, 4) | 60 | 225 | **6454** | — |

No CONFLICT, failure or exception anywhere, and no row flips.

**OK 10. Numerical sanity.**
- `validate_neg.py` on new rows (`run_validate.log`), at n ∈ {7, 20, 100, 400, 1500} and (r, s) ∈ {(1/4, 1), (1/2, 2),
  (1/8, 1/2)}, 90 runs with no violation. Rows:
  - `1^6 2^-4 3^-3 4^1 5^-1` (w = −½, m = 1, sin < 0, main k = 2, 3);
  - `1^8 2^-6 3^-7 4^-1 5^1` (w = −5/2, m = 3, sin < 0, k = 2, 3);
  - `1^7 2^-7 3^-10 4^-2 5^3` (w = −9/2, m = 5, sin < 0, k = 2, 3);
  - `1^3 2^-4 3^-2 5^-10` (w = −13/2, m = 7, sin < 0);
  - the outlier (w = −15/2, m = 8);
  - `1^2 2^-6 3^-8 4^4` (kreq > k_main).
- The author's six validation rows reproduce, with ratios 5.3e−6 to 2.4e−2.
- Whole-chain pointwise test (`chain_test.py`, 2500-bit Arb, exact a(n)), 13 rows / 16 (row, r, s) runs, every n ≤ 3000
  in every subclass with N ≥ s·kreq². In total 45,768 points:
  - |a(n) − N^{−ν/2}ΛI_{w−1}(x)|, normalized, is ≤ Σ coef x^b e^{−βx} everywhere (max ratio 0.985; the (a) bound is
    asymptotically sharp, as in review 1);
  - at all 40,099 points where T/ℓ < 1, sgn a(n) = sgn Λ.
- Independent exact signs by multimodular arithmetic (`exact_crt.py`: nmod_poly modulo 18 primes near 2⁶², then CRT,
  with a range guard). This shares no code with `signs.EtaCoeffs` or with the recurrence. Results:
  - all 225 rows for n ≤ 10001, and the outlier to 32768: 0 violations (`exact_all.log`);
  - 11 rows to n = 30000, well beyond their n₀: 0 violations (`exact_crt_spot.log`).

**OK 11. `exact_check_ext.py`.**
- The log-derivative recurrence is right: q F′/F = Σ_j b(j)q^j with b(j) = −Σ_{d|j} e_d d σ(j/d), so
  n a(n) = Σ b(j)a(n−j).
- The slicing `a[n−1::−1]` pairs b(j) with a(n−j).
- n < p, so n is invertible mod p.
- Overflow: terms are < 2^40, and ≤ 2^15 of them sum to < 2^55 in int64. numpy integer dot does not use BLAS. ✓
- The cross-check compares every coefficient that the sign test uses (`c[n] % p`), so it tests what it claims.
- Reran it: the same log (`exact_check_ext_rerun.log`).

## Not checked
- The w-independent parts reviewed earlier (Farey dissection, cusp expansion, B′ majorant, Row internals): I relied on
  reviews 1 and 3, apart from the spot checks above.
- No literature beyond the DLMF formulas cited in the method.
