# Adversarial review: row `1^4 2^4 3^-2` (`holomorphic_residues.md` §3, `scripts/holo_row144.py`), 2026-12-06

**Bottom line: no GAP and no RISK found. The PROVED verdict stands.** The claim is a(n) > 0 for n ≡ 0 (mod 3) and
a(n) < 0 for n ≡ 1, 2 (mod 3), for all n ≥ 0. Its proof is complete, given the cited theorems: GHN/Ligozat, Sturm,
Atkin–Lehner–Li, Li's theorem at p | level, Deligne, and the Diamond–Shurman Eisenstein basis.
- I re-derived every step. The effective multiplicity-one argument is valid as stated; the level 864 is correct, and
  in fact conservative.
- The 3-power case analysis cannot produce a too-small bound: the true structure always survives the filters.
- I checked all numerical consequences independently, with my own coefficients and my own Hecke code.

The findings are all NOTEs. The most important one:
- **NOTE 1.** The write-up omits a load-bearing filter. For the two nontrivial cusp components the data also fit the
  case-A recurrence, with a = ±4√−3. That fit is excluded only by Deligne at p = 3 (|a| ≤ 6), which the write-up never
  says.

The remaining NOTEs:
- an off-by-one in the stated threshold (n ≥ 29, not 28);
- a missing derivation of the closed form of W(b);
- a missing justification of the level 864;
- unasserted hypotheses and constants in the script.

Reviewer scripts and outputs are in `review_row144/`. Run each from the project folder with `python -P`.

## What was checked independently, and how

1. **Rerun.** `python -P scripts/holo_row144.py` reproduces `data/holo_row144.log` line for line, timings aside
   (38 s; `review_row144/rerun_holo_row144.out`).
2. **Coefficients, by two routes that do not use EtaCoeffs** (`review_row144/coeffs.py`, `.out`).
   - Exact log-derivative recurrence for n ≤ 3000.
   - Jacobi/Gauss product F = f₁³(q)·f₁³(q²)·φ(−q)ψ(q)/P(q³)², with f₁f₂ = φ(−q)ψ(q), modulo two 62-bit primes and
     reconstructed by CRT, for n ≤ 425000.
   - Results: 0 mismatches between the two routes, and 0 mismatches against the project's EtaCoeffs for n ≤ 250000.
     The pattern `+--` holds for every n ≤ 425000, beyond the script's 250000. The table `review_row144/a_indep.npy`
     feeds the other checks.
3. **g ∈ M₃(Γ₀(144), χ₋₄)** (`review_row144/modular.py`, `.out`).
   - GHN by hand:
     - Σδr_δ = 24;
     - Σ(144/δ)r_δ = 192 ≡ 0 (mod 24);
     - s = ∏δ^{r_δ} = 2¹⁶/3², so the character is ((−1)³s/d) = χ₋₄.
   - Ligozat orders at every cusp of Γ₀(144) are ≥ 0. They are 0 at the cusps with d ∈ {3, 6, 9, 12, 18, 36}, so g is not
     a cusp form, which is consistent with the Eisenstein components.
   - Numerically (mpmath.eta, 40 digits), g(γτ) = χ₋₄(d)(cτ+d)³g(τ) on 30 random γ ∈ Γ₀(144), both signs of c, to 6e−35.
     12 of them have χ₋₄(d) = −1, so the character test is not vacuous.
   - Control: γ ∈ Γ₀(24) \ Γ₀(72) fails 12 of 12 times.
   - GHN in fact already holds at level 72, and g passes the same test on Γ₀(72). So level 144 is conservative (NOTE 7).
4. **Hecke formulas.** By reading the code:
   - `v_coef` is DS Prop 5.3.1 with χ(d)d^{k−1}, and `Tp_of` is T_p for p ∤ 144.
   - For N = 0 the code returns 0. The true constant term is σ_{k−1,χ}(m)·b(0), so this is right only because b(0) = 0
     (NOTE 6).

   Mutations (`review_row144/mutations.py`, `.out`): a trivial character, weight factor p¹ instead of p², or one
   perturbed coefficient g(385) all give "T₅V ⊄ V ⇒ NOT PROVED". So does the write-up's control: drop T₂₉g.
5. **The Hecke decomposition, re-implemented** (`review_row144/hecke.py`, `.out`). It uses my coefficients, a different
   basis (T_w g for w ∈ {1, 5, 7, 11, 13, 17, 19, 41, 47, 7·7}, as compositions of prime T_p) and no code from the proof.
   - **Span and stability.** Same 10-dimensional span as the proof's {T_m g}. Exactly T_p-stable for all 81 primes
     5 ≤ p ≤ 431, on coefficients 0..80. The T_p matrices commute.
   - **Eigenvalues.** A 50-digit numerical eigen-decomposition reproduces the log: (T₅, T₇) and |u(0..3)| for all 10
     components, the Eisenstein y-values (1/56, ±2/7 = u(1), …), and Σ_cusp|u(0)| = 1.2321429.
   - **Multiplicity-one consequence, far past p = 431.** g_μ(N) = λ_μ(N′)u_μ(b) holds for every odd N ≤ 34693 and every
     μ. λ is built from its prime values by the Hecke recursion, and the maximum relative error is 9e−41.
   - **Deligne consistency.** Over the primes 5 ≤ p ≤ 34693:
     - the cusp components have max |λ(p)|/(2p) = 0.99997;
     - the Eisenstein components have |λ(p) − A(p) − B(p)p²| < 3e−40.
   - **Write-up remarks.**
     - CM components (T₅ = ±8): λ(p) = 0 at p = 7, 11, 19, 23, 31, 43.
     - The other four: λ(p) ∈ √−3·ℤ at p ≡ 3 (mod 4).
   - **3-power data.** Four cusp components have u(b) = 0 for 1 ≤ b ≤ 9. The other two have u(b+1)/u(b) = ±√−3 exactly
     for b = 1..8, with |a|² = 3, as Li predicts for 3 ∥ level.
6. **The cusp 3-power logic** (`review_row144/candidates.py`, `.out`, run on an instrumented copy of the script).
   - The two nontrivial components produce the candidates ('A', ∓4√−3) and ('B', ∓√−3). 'A' is dropped by the
     `|a| ≤ 6` filter, since |4√−3| = 6.93.
   - Without that filter the script stops with NOT PROVED. So the filter is load-bearing (NOTE 1).
   - Exhaustive case analysis of the candidate logic (lines 325–379): the true structure is always among the kept
     candidates, and the reported K is the maximum over them. So a false PROVED would need a wrong theorem, not a wrong
     candidate. The cases:
     - A with u₂ ≠ 0: a is determined uniquely and the fit passes. It is admissible, since a_f(3) = α − ᾱ ∈ iℝ with
       |a| ≤ 6; |a| = 6 or an ambiguous ball gives NOT PROVED.
     - A with u₂ = 0 = u₁: the 'zero' candidate, K = 0, which is correct.
     - A with u₂ = 0 ≠ u₁: no candidate, so NOT PROVED.
     - B with u₂ ≠ 0: true a, with |a| ≤ √3.
     - B with u₂ = 0: 'B0', K = |u₁|/3, which is correct.
   - The case-A bound |A| + |B| ≤ (2|u₂| + 6|u₁|)/r is correct. Here r = √(36 + a²) = α − β for a ∈ iℝ.
   - Requiring a purely imaginary is correct: αβ = χ₋₄(3)·9 = −9 and |α| = 3 force β = −ᾱ.
7. **Eisenstein part, by hand and exactly** (`review_row144/thresholds.py`, `.out`).
   - The 4 pairs are the only primitive (ψ, φ) with ψφ = χ₋₄ and uv | 144. The Eisenstein dimension 24 matches the cusp
     count formula.
   - T₅/T₇ identify the pairs uniquely: (26, −48) → (1, χ₋₄), and so on.
   - σ^{A,B}(N′) = N′²B(N′)T₂(N′), since AB = χ₋₄ and B is real.
   - W(0) = 1/7 or −1/14, and W(1) = −4/7. The closed form for b ≥ 2 is proved below (NOTE 3) and checked exactly for
     b ≤ 200.
   - Signs: +, −, − on N ≡ 1, 5, 9 (mod 12), that is n ≡ 0, 1, 2 (mod 3).
8. **Threshold constants.**
   - ∏_{p≥5}(1 − p⁻²) = 9/π² = 0.91189065 exactly. The script's lower bound 0.911890 is valid.
   - sup d(N′)/N′^{1/3} over gcd(N′, 6) = 1 is 1.22284, attained at N′ = 35. That is ≤ 1.23.
   - My own recomputation gives N₀ = 114, with the worst case at b = 0, N′ ≡ 5 (mod 12) (ρ = 18.92). For b ≥ 3 every
     N′ ≥ 1 already qualifies.
   - |W(b+1)/W(b)| ≥ 8.72, so ρ_{b+1}/ρ_b ≤ 0.35.
9. **The whole inequality, on data** (`hecke.py` §5). For every N = 4n+1 ≤ 1,700,001:
   - |b(N) − N′²T₂(N′)W| ≤ d(N′)N′·Σ_cusp|u_μ(b)|, which is the Deligne envelope.
   - The maximum ratio is exactly 1, at N = 3¹² (N′ = 1, where u_μ(12) is real: an equality case, not a near-violation).
   - For N ≥ 114, using the actual d and T₂, the main term exceeds the envelope by a factor of at least 1.887 (at N = 125).

## Findings

1. **NOTE (load-bearing step missing from the write-up): the case-A exclusion.** `holomorphic_residues.md:122-124`
   says "a candidate is kept only if it fits all of these". But for the two components with T₅ = −2, T₇ = ±4√−3 the
   exact data fit **both** structures: case A with a = ∓4√−3, and case B with a = ∓√−3.
   - Case A is discarded at `holo_row144.py:359` (`not (aa.a == 0) or ar > 6`), because |4√−3| > 6.
   - The justification is Deligne at p = 3 when 3 ∤ level(f): the Satake roots satisfy |α| = |β| = 3 and αβ = −9, so
     a_f(3) = α − ᾱ is purely imaginary and |a_f(3)| ≤ 6.
   - Without this filter the script says NOT PROVED (`candidates.out`).
   - *Fix:* in step 7 state the two admissibility conditions and why they hold:
     - case A needs a ∈ iℝ with |a| < 6;
     - case B needs |a| ≤ 3 (in fact |a|² = 3 or a = 0 by Li).

     State the case-A bound (|A| + |B| ≤ (2|u₂| + 6|u₁|)/√(36 + a²), so |u(b)| ≤ that·3^{b−1}), and record that the
     A-fit with a = ±4√−3 is rejected by Deligne. Also note that every possible true structure survives the filters, so
     the maximum over the kept candidates is a valid bound.
2. **NOTE: off-by-one in the threshold.**
   - N = 4n+1 ≥ 114 means n ≥ 29, not 28: n = 28 gives N = 113.
   - Occurrences:
     - `holo_row144.py:420` prints `(worstN − 1)//4` (floor);
     - `holomorphic_residues.md:11` and `:130`;
     - `README.md:28`;
     - `certified_rows.md:432`.
   - Harmless, because the exact check runs to 250000.
   - *Fix:* use ⌈(worstN − 1)/4⌉ and say n ≥ 29 (or "n > 28").
3. **NOTE: closed form of W(b) is asserted, not derived.**
   - `holomorphic_residues.md:114` says "checked for b ≤ 59", but the tail b ≥ 60 uses the formula.
   - `holo_row144.py:402` cites "holomorphic_residues.md section 5" for a derivation that is not there; §5 is the
     citation list.
   - The derivation is three lines. For b ≥ 1 only (1, χ₋₄) and (χ₋₄, 1) contribute, since χ₋₃(3) = χ₁₂(3) = 0, and
     χ₋₄(N′) = (−1)^b.
   - With s_j = Σ_{i≤j}(−9)^i = (1 − (−9)^{j+1})/10, we have σ^{1,χ₋₄}(3^j) = s_j and σ^{χ₋₄,1}(3^j) = (−1)^j s_j.
   - Both pairs contribute (−1)^b(s_b + 24s_{b−1} − 81s_{b−2})/56. Hence, for b ≥ 2,

         W(b) = (−1)^b(−56 + 216(−9)^{b−1})/280 = −(−1)^b/5 − 27·9^{b−1}/35.

   - *Fix:* put this in step 6 and correct the code comment.
   - Also, `holo_row144.py:417` claims "|W| × > 8.9" per step. At b = 2 → 3 the ratio is 8.72; the conclusion (a factor
     < 1/2) is unaffected.
4. **NOTE: the level of the depleted series is stated, not justified.** `holomorphic_residues.md:97-100`.
   - The justification: for f of level M | 144, U_p preserves level M when p | M and raises it to pM otherwise, and V_p
     multiplies the level by p. So the 6-depleted series of any t = 1 eigenform has level dividing 864. Worst cases:
     144 → 288 → 864 and 16 → 32 → 288.
   - Sharper: p-depletion is (1/p)Σ_j f(τ + j/p) subtracted from f, which is modular on Γ₀(lcm(M, p²)) because
     cond χ₋₄ = 4 divides lcm(M, p²)/p. So everything already lies in level 144, and primes p ≤ 71 would suffice.
   - The script's 432 is therefore valid and conservative.
   - *Fix:* add the first sentence, and cite U_p/V_p level behaviour (DS §5.2, or Atkin–Lehner) in §5.
5. **NOTE: classification wording.** `holomorphic_residues.md:102-103` says "6 have |T₅| ≤ 10, so they are cuspidal;
   Eisenstein eigenvalues at 5 are ±24 or ±26".
   - The logic runs the other way. These 6 are cuspidal because T₅ ∉ {±26}, the only Eisenstein values in this space.
     |T₅| ≤ 10 is then a Deligne consistency check, which is what the code does (`holo_row144.py:293-298`).
   - ±24 does not occur for the four pairs present.
   - *Fix:* reword.
6. **NOTE: the script does not assert its own hypotheses or tie its constants to the Sturm bounds.**
   - `holo_row144.py:237` prints the Ligozat result but never asserts it.
   - GHN (the level and the character) is not checked in code at all.
   - `BCOEF = 80` and `PMAX = 431` (lines 44-45) are bare constants: with PMAX = 101 or BCOEF = 40 the script still
     prints PROVED (`mutations.out`).
   - `v_coef` (line 124) returns 0 for N = 0, which relies on b(0) = 0.
   - `first2` (line 347) picks max(|u₁|/3, |u₂|/9) by an arb comparison, which could pick the smaller value if the
     balls overlapped. Here they are 0.4949 vs 0.2857, so this is harmless.
   - *Fix:*
     - `assert eta_holomorphic(...)`;
     - assert the two GHN congruences at N = 144, and that (−1)^k·∏δ^{r_δ} is −1 times a rational square, so the
       character is χ₋₄;
     - compute the indices and assert BCOEF ≥ 3·288/12 and PMAX ≥ the largest prime ≤ 3·1728/12;
     - assert g[0] == 0;
     - use max(u1b.upper(), u2b.upper()).
7. **NOTE: conservative choices, harmless.**
   - g already lies in M₃(Γ₀(72), χ₋₄).
   - Li gives |a_f(3)| = √3 (3 ∥ level) or 0 (9 | level), not just ≤ 3. The data show a = ±√−3.
   - Every N′ ≥ 1 qualifies from b = 3 on, not only from b = 59.
   - None of these changes the verdict.

## What I did not check

- I did not re-derive the cited theorems themselves: Li's newform theory and the a_p statement for p | level, Deligne,
  DS Thm 4.5.2 and Prop 5.2.3, and Sturm with character. I only checked that their hypotheses hold: weight 3, χ₋₄ of
  conductor 4 prime to 3, and levels dividing 144.
- I did not identify the six cusp newforms by label or level, since there is no network/LMFDB access. Their eigenvalue
  data are consistent with CM forms of level dividing 144 and with Li (|a₃|² = 3). The proof does not need the labels.
- The multiplicity-one step is a theorem-based argument. My numerical confirmation of it goes up to m ≤ 34693 only,
  limited by the 1.7·10⁶ coefficients.
- I did not audit `signs.EtaCoeffs` line by line. Its output is replaced by my independent coefficients, and the proof
  still says PROVED on them (`mutations.out`, baseline).
- I did not look at the other parts of `holomorphic_residues.md` (§1, §2, §4), which were reviewed before
  (`review_holo.md`).
