# Adversarial review: `holomorphic_residues.md` / `scripts/holo_identity.py` (2026-12-06)

**Bottom line: no GAP and no RISK found.** Both identities are true, and the proofs are complete given the cited
theorems (Apostol Thm 3.4, Diamond–Shurman Thm 4.6.2, the level-1 valence formula, Legendre) and the earlier-reviewed
`zero_proof.py`:
- row `1^5 2^2 3^-3`: G_r = Eisenstein combination E'_r for r = 2, 5;
- row `1^2 2^1 3^-2 4^2`: g_R = ∓(Θ_R/24 + Θ9_R/8) for R = 9, 21.

The closed sign formulas (§1) and the Legendre argument (§2) are correct. All findings below are NOTEs: hypotheses
the code does not assert (true for the data used), fragile residue bookkeeping, and gaps in the write-up's wording.
One stated number (n₀ = 141) is reproducible only with non-default parameters that the stated command omits.

Reviewer scripts and outputs are in `review_holo/`. Run each from the project folder with `python -P`.

## What was checked, and how

1. **The proof script.** `python -P scripts/holo_identity.py` gives PROVED four times, and both closed-form checks
   hold to 10⁴ (25 s).
2. **Multipliers, recomputed with an independent formula** (`review_holo/knopp_check.py`, `.out`). The η multiplier
   is recomputed in Knopp's Jacobi-symbol form, with no Dedekind sums, on every Schreier generator:
   - (A) the multiplier of G is χ₁₂(d) on all 1825 generators of Γ₀(864)∩Γ₁(6) with c ≠ 0. The test is not
     vacuous: 942 of them have χ₁₂(d) = −1.
   - (B) χ_j = 1 for every generator and every j:
     - for G with P = 6;
     - for g, Θ and Θ9 with P = 24, on 5160 generators each.
   - (C) Θ/g and Θ9/g have multiplier 1 on all generators.
   - All of A, B and C give 0 failures.

   The c < 0 reduction is right in both scripts:
   - `char_matches`: for weight 2, v(γ) = (−1)^w v(−γ), and χ(−d) = χ(d) is asserted via χ(−1) = (−1)^w.
   - `ratio_trivial`: weight 0, so v(−γ) = v(γ).

   The skipped c = 0 generators are T^b (Q ≥ 3, so −I ∉ Γ'), and they act trivially because every α is an integer.
   The (−i)^w factor is right: with it omitted the check fails (`mutations.out`). Checking on generators suffices,
   because each object tested is a character of Γ':
   - v_G (integral weight, G ≢ 0);
   - the weight-0 ratios;
   - χ_j (zero_residues.md Step 1.6).
3. **Eisenstein normalization, numerically** (`review_holo/numerics.py` test 1, `numerics12.out`).
   - Setup: E = δ(A)L(−1,B) + 2Σσ^{A,B}(n)qⁿ, with σ^{A,B}(m) = Σ_{d|m}A(m/d)B(d)d, and L(−1,χ₁₂) = −B_{2,χ}/2 = −2.
   - Test: E(tγτ) = χ₁₂(d)(cτ+d)²E(tτ) for γ ∈ Γ₀(12t), all 4 pairs, t ∈ {1,2,3,6}, 48 random γ with c of both signs.
     Worst relative error 1e−46.
   - Controls fail, as they should:
     - E^{1,χ₁₂} without its constant term;
     - the trivial character.
   - So `eis_coeffs` = σ matches DS (E − const)/2, and E'_r = Σ(x_i/2)E_i(t_iτ) − Σ x_i·const_i/2.
   - Constant term: the A = 1 terms are exactly the (1, χ₁₂) ones, with Σx_i = 0 for both r. So the constant term is 0.
   - All four pairs are legitimate:
     - primitive: conductors 1, 12, 3, 4;
     - AB = χ₁₂, checked by hand: χ₋₃χ₋₄ = χ₁₂ at 5, 7, 11;
     - even, matching k = 2;
     - (A, B) ≠ (1, 1);
     - levels 12t | 72 | 864.
4. **The identities as functions, numerically** (tests 2–4, `numerics34.out`). The η product is evaluated directly
   at points with Im τ = 1/|c|, near cusps.
   - G(γτ) = χ₁₂(d)(cτ+d)²G(τ) on Γ₀(24).
   - On Γ₀(864)∩Γ₁(6), G_r and E'_r pick up the same factor χ₁₂(d)(cτ+d)² (to 1e−45), and |G_r − E'_r|/|G_r| ≈ 1e−46.
   - Θ/g and Θ9/g are invariant on Γ₀(576)∩Γ₁(24). On the sampled elements of Γ₀(576), Θ/g is in fact invariant for
     every d mod 24.
   - g_R/g, Θ_R/g and Θ9_R/g are invariant, and |D|/|g_R| ≈ 1e−44.
5. **Cusp coverage** (`review_holo/cusp_count.py`, `.out`). Cusps are counted independently, as orbits of
   {(a b; 0 d) : d ≡ 1 (Q)} and ±I on the primitive vectors mod M (the cusps of Γ(M)):
   - Γ₀(864)∩Γ₁(6): 48;
   - Γ₀(576)∩Γ₁(24): 192.

   Each orbit is hit exactly once by `Group.cusps`.
6. **Holomorphy test and residues** (`mutations.out`).
   - Row 3, with α = 1: R = 9, 21 give rF = 8, 20, and both pass.
   - The exponential classes rF = 0, 4, 12, 16 all fail at cusp 0 (λ = 1/288).
   - Ligozat for Θ at every c | 576: the order is 0, 18 or 0 for gcd(c, 4) = 1, 2 or 4. Θ9 gives the same pattern,
     with gcd(c, 36) in place of gcd(c, 4). All orders are ≥ 0.
7. **Coefficient bound.**
   - Setup: f = D²⁴ has trivial multiplier and weight 24w. Φ = ∏ f|γ_i over the μ cosets, and ord_∞Φ ≤ 2wμ unless
     Φ = 0. Hence exponents ≤ wμ/12 suffice: 576 for row 1, 1152 for row 3.
   - The code checks exponents 0…⌊wμ/12⌋+1, which covers:
     - exponents outside the residue class (where the Eisenstein part must vanish);
     - exponent 0, through the constant-term check.
   - D is holomorphic at ∞ because every α ≥ 0.
8. **Independent coefficients** (`review_holo/indep_coeffs.py`, `.out`). Coefficients come from the log-derivative
   recurrence n·a(n) = Σc(k)a(n−k), with no flint and no EtaCoeffs. They are exact for n ≤ 3000, and computed modulo
   two primes near 2²⁰ for n ≤ 40000. Each comparison below gives 0 mismatches:
   - the closed formulas −(2+χ₋₄(n))nT(n) and (2^{j+2}−χ₁₂(m′))m′T(m′);
   - the full Eisenstein identity for r = 2 and r = 5 at every n, including n outside the class;
   - a(n) = −χ₈(N)(r₃(N)/24 + r₃(N/9)/8), with r₃ counted by brute force.

   The minimum of r₃(N) over N ≡ 1 (mod 4), N ≤ 160001, is 6.
9. **The algebra, redone by hand.**
   - §1: the four divisor-sum reductions, both class computations (only t = 1 survives for n ≡ 5, only t = 2 for n ≡ 2;
     η(m′) = (−1)^j, (−1)^jε(m′) = χ(m′)), and T(m) > 0 (each factor ≥ 1 − 1/p). Spot checks: a(2) = 3, a(5) = −12,
     a(11) = −12.
   - §2: N ≡ 9, 21 (24) gives N ≡ 1, 5 (8). N ≡ 1 (4) is never 4^a(8b+7), so r₃(N) ≥ 1. Spot checks: a(2) = −2,
     a(5) = 2.
10. **Thresholds for the other residues.** `certify_pos.py "<row>" +-0+-0` gives:
    - n₀ = 172 for row 1;
    - n₀ = 146 for row 3 with default parameters, and 141 with `60 1/8 1/2`.

    certify_pos skips the '0' classes, so it does not depend on this proof.

## Findings

1. **NOTE: Eisenstein hypotheses are not asserted by the code.** `holo_identity.py:183-190`, with `EIS2` at 233-240.
   - What the code checks: v_G = χ_{eis_char}(d), and uvt | M.
   - What it never checks, for each term: AB = eis_char, (AB)(−1) = (−1)^k, primitivity, (A,B) ≠ (1,1) when k = 2.
   - All of these hold for the data (item 3), so this is not a gap. But the script is the proof, and a wrong table entry
     would pass the character test.
   - *Fix:* in `prove_identity`, assert CHI[A](n)·CHI[B](n) == CHI[eis_char](n) for n mod lcm(cond), the parity,
     not (A == B == 1), and that A, B come from a table of primitive characters.
2. **NOTE: the constant-term check ignores B.** `holo_identity.py:188-190` sums x_i over A_i = 1 without weighting by
   L(1−k, B_i). This is right only because every A = 1 term has B = χ₁₂.
   - *Fix:* compute Σ x_i·L(1−k,B_i) exactly, with L(1−k,χ) = −B_{k,χ}/k, or assert that B_i = eis_char whenever
     A_i = 1.
3. **NOTE: residue bookkeeping fails silently.** `holo_identity.py:192-200` and 211. The principal-part test uses
   rF = R − α; the coefficient check uses R.
   - The conversion is correct (rF = 8, 20).
   - But if α were dropped, rF = 9 would select an identically zero class of g (exponents ≡ 10 mod 24). That class
     passes the principal-part test vacuously (reviewer ran it), and the proof would still print PROVED.
   - *Fix:* assert that F_g has a nonzero coefficient in class rF below N. Add the row-3 negative control to §3 of the
     write-up: classes rF ≡ 0 (mod 4) other than 8, 20 fail at cusp 0 with λ = 1/288. §3 currently has a control for
     row 1 only.
4. **NOTE: hidden α assumptions.**
   - `series` (`holo_identity.py:144-147`) silently drops exponents m < 0.
   - `char_matches` and `ratio_trivial` (lines 104-105, 117-118) skip the c = 0 generators, which presumes integral α
     (char_matches) or integral α_X − α_g.

   Both hold here: α = 0 for G, Θ and Θ9, and α = 1 for g.
   - *Fix:* assert α ∈ ℤ and α ≥ 0 for every series in `prove_identity`.
5. **NOTE: holomorphy of Θ_R and Θ9_R is not argued** (`holomorphic_residues.md:66`). Ligozat shows that Θ and Θ9 are
   holomorphic at the cusps. Θ_R is a finite sum of Θ(τ + j/24), and τ ↦ τ + j/24 permutes the cusps, so Θ_R is
   holomorphic at every cusp too.
   - *Fix:* add that sentence.
   - *Also add:* checking c | 576 suffices, because the Ligozat order depends only on gcd(c, δ) with δ | 576.
6. **NOTE: §1 step 3 omits two facts the code relies on** (`holomorphic_residues.md:32-33`).
   - *Fix:* state that D has multiplier χ₁₂(d) on Γ', so that D² (or D²⁴) is invariant.
   - *Fix:* state that the coefficient check covers every exponent 0…577: those ≢ r (mod 6), where E'_r must vanish,
     and the constant term, through the L(−1,χ₁₂)Σx_i check. The code does both.
7. **NOTE: n₀ and the logs.** `holomorphic_residues.md:10-11` states n₀ = 141 for row 3, but the command it gives,
   `certify_pos.py "<row>" +-0+-0`, yields 146 with defaults. 141 needs `60 1/8 1/2`, as `certified_rows.md:433`
   records. Both values are below 10⁴, so the conclusion stands.
   - certify_pos labels the '0' classes "zero residue (handled by zero_proof.py)". Here they are nonzero classes,
     handled by `holo_identity.py`.
   - `data/certify_w_pos.csv:146,151` still record FAILED for both rows.
   - No log of the `+-0+-0` runs or of `holo_identity.py` is saved.
   - *Fix:*
     - give the parameters in the command;
     - change the label (e.g. "excluded: handled elsewhere");
     - save `data/holo_identity.log` and the two certify_pos outputs.
8. **NOTE: two headlines overstate.**
   - `holomorphic_residues.md:3` says "Both rows are now proved for all n". That depends on the certify_pos part, which
     is unreviewed, as the status line (l. 13-14) itself says.
     - *Fix:* add "(identities reviewed; certify_pos part pending)".
   - `README.md:20-21` says "the generating function is exactly … ∓(θ³/24 + θ³(9τ)/8)". It is the residue-class
     restriction.
     - *Fix:* write "the exponent-9 (resp. 21) mod 24 part of g(τ) = G(4τ) equals the same part of
       ∓(θ³/24 + θ³(9τ)/8)".
9. **NOTE: conservative choices, harmless.**
   - The bound uses the SL₂ index μ. Since −I ∉ Γ', the PSL₂ index is μ/2, so the bound is twice what is needed.
   - `eis_level=864` forces M = 864, although lcm(6, 36, 72) = 72 would do.
10. **NOTE: citation.** DS Thm 4.5.2 is for k ≥ 3. For k = 2 the statement used is Thm 4.6.2: E₂^{ψ,φ}(tτ) ∈
    M₂(Γ₀(uvt), ψφ) when (ψ,φ) ≠ (1,1).
    - *Fix:* cite 4.6.2 and say that (ψ,φ) ≠ (1,1) holds.
