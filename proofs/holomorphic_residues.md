# Holomorphic residue classes: the last three open rows (2026-12-06)

**Bottom line.** The three rows that the circle method cannot decide are now proved. On their polynomial-growth
residues, the generating function is an explicit holomorphic modular form whose coefficients have a provable sign.
- **`1^5 2^2 3^-3`.** On n ≡ 2, 5 (mod 6) it is an Eisenstein series: a closed divisor-sum formula, proved exactly
  (`scripts/holo_identity.py`).
- **`1^2 2^1 3^-2 4^2`.** On n ≡ 2, 5 (mod 6) it is ∓(r₃(N)/24 + r₃(N/9)/8), with N = 4n+1, where r₃ counts sums of
  three squares. Proved exactly (`holo_identity.py`); the sign comes from Legendre's three-square theorem.
- **`1^4 2^4 3^-2`.** Every residue is holomorphic, and the form has a nonzero cusp part. It splits exactly into 4
  Eisenstein and 6 cuspidal Hecke eigencomponents. With Deligne's bound for the cusp part the sign holds for
  n ≥ 29 (N = 4n+1 ≥ 114), and n ≤ 250000 is checked exactly (`scripts/holo_row144.py`).
- For the first two rows the other residues (0, 1, 3, 4 mod 6) grow exponentially and are certified by `method_pos.md`
  (log: `data/certify_pos_holo_rows.log`; both below the exact check to 10⁴):
  - `1^5 2^2 3^-3`: n₀ = 172, by `python -P certify_pos.py "1^5 2^2 3^-3" +-0+-0 60 1/4 1`;
  - `1^2 2^1 3^-2 4^2`: n₀ = 141, by `python -P certify_pos.py "1^2 2^1 3^-2 4^2" +-0+-0 60 1/8 1/2`.

  The `0` entries in the pattern only tell certify_pos to skip those classes; its message calls them "zero residue",
  but here they are the holomorphic classes proved below.
- **Review status:**
  - Rows 1–2 (§1–§2): independently reviewed, no gap (`review_holo.md`).
  - The certify_pos part: reviewed, no gap (`review_findings.md`, review 3).
  - Row 3 (§3): reviewed, no gap (`review_row144.md`, review 5).

## 1. Row `1^5 2^2 3^-3` (pattern `+-++--`, weight 2)

G = η(τ)⁵η(2τ)²/η(3τ)³ = F (α = 0). By Gordon–Hughes–Newman it is weakly holomorphic of weight 2 on Γ₀(24) with
character χ₁₂ = (12/·). The script also checks that its eta multiplier equals χ₁₂(d) on every generator of Γ' below.

**Identity (proved).** For r ∈ {2, 5}, G_r = Σ_{n ≡ r (6)} a(n)qⁿ equals E'_r = Σ x_i σ^{A_i,B_i}(n/t_i) qⁿ, with
σ^{A,B}(m) = Σ_{d|m} A(m/d)B(d)d. Here E'_r is a rational combination of Eisenstein series E₂^{A,B}(tτ), with
(A, B) ∈ {(1,χ₁₂), (χ₁₂,1), (χ₋₃,χ₋₄), (χ₋₄,χ₋₃)} and t | 6. The coefficients x_i are listed in `holo_identity.EIS2`.
- **The Eisenstein side.** All pairs are primitive with AB = χ₁₂ and (A, B) ≠ (1, 1), both asserted in the code.
  So E'_r ∈ M₂(Γ₀(864), χ₁₂) (Diamond–Shurman Thm 4.6.2, weight 2).
- **Its constant term** is L(−1,χ₁₂)·Σ_{A_i=1} x_i/2 = 0. Every A_i = 1 term has B_i = χ₁₂, which is also asserted.
- Proof steps:
  1. **Modularity.** G_r transforms with G's multiplier on Γ' = Γ₀(864) ∩ Γ₁(6) (index 3456): the translate test of
     `zero_proof.py` passes, and that multiplier is χ₁₂(d), checked on all 1829 Schreier generators. So
     D = G_r − E'_r transforms with χ₁₂(d)(cτ+d)², and D² is invariant.
  2. **Holomorphy.** G_r is holomorphic at all 48 cusp classes: every principal-part coefficient vanishes exactly.
  3. **Valence argument.** The code checks every coefficient of D with exponent ≤ 2·3456/12 = 576: the constant term
     and the exponents outside the class r too. All vanish, so D = 0 by the valence argument of `zero_residues.md`,
     applied to D²⁴.

**Sign (proved).** Write χ = χ₁₂, ε = χ₋₄, η = χ₋₃ (χ = εη) and T(m) = Σ_{e|m} χ(e)/e for gcd(m, 6) = 1.
T(m) = ∏_{p^k ∥ m}(1 + χ(p)/p + … + χ(p)^k/p^k) > 0, since every factor is ≥ 1 − 1/p.
- For gcd(n, 6) = 1: σ^{1,χ}(n) = nχ(n)T(n), σ^{χ,1}(n) = nT(n), σ^{η,ε}(n) = nε(n)T(n), σ^{ε,η}(n) = nη(n)T(n).
- **n ≡ 5 (mod 6):** only t = 1 terms survive, and η(n) = −1, χ(n) = −ε(n), so
  a(n) = nT(n)[χ(n)/2 − 1 − ε(n)/2 + η(n)] = **−(2 + χ₋₄(n))·n·T(n) < 0**.
- **n ≡ 2 (mod 6):** write n = 2^{j+1}m′ with m′ odd and j ≥ 0. Only t = 2 terms survive, with m = 2^j m′ ≡ 1 (mod 3),
  so η(m′) = (−1)^j. The four divisor sums at m reduce to m′:
  - σ^{1,χ}(m) = m′χ(m′)T(m′) and σ^{χ,1}(m) = 2^j m′T(m′);
  - σ^{η,ε}(m) = (−1)^j m′ε(m′)T(m′) and σ^{ε,η}(m) = (−2)^j m′η(m′)T(m′).

  Hence a(n) = **(2^{j+2} − χ₁₂(m′))·m′·T(m′) ≥ 3m′T(m′) > 0**.
- Both formulas agree with the exact a(n) for n ≤ 10⁴, and the reviewer checked them independently to 40000.

## 2. Row `1^2 2^1 3^-2 4^2` (pattern `+--+-+`, weight 3/2)

g(τ) = G(4τ) = η(4τ)²η(8τ)η(12τ)⁻²η(16τ)² = Σ a(n) q^{4n+1}, so N = 4n+1. The class n ≡ 2 (6) is N ≡ 9 (24), and
n ≡ 5 (6) is N ≡ 21 (24).

**Identity (proved).** For n ≡ 2 (mod 3) and N = 4n+1: **a(n) = −χ₈(N)·(r₃(N)/24 + r₃(N/9)/8)**, where r₃(N/9) = 0 unless
9 | N. Equivalently, g_R = ∓(Θ_R/24 + Θ9_R/8) for R = 9, 21: the restrictions to the class R mod 24 of
Θ = θ³ = η(2τ)¹⁵/(η(τ)⁶η(4τ)⁶) and Θ9(τ) = Θ(9τ).
- Proof steps:
  1. **Modularity.** g_R, Θ_R and Θ9_R all transform with g's multiplier on Γ' = Γ₀(576) ∩ Γ₁(24) (index 9216):
     - each translate test passes on all 5164 generators;
     - the weight-0 eta quotients Θ/g and Θ9/g have multiplier 1 there (exact Dedekind sums; independently
       reconfirmed with Knopp's formula by the reviewer).
  2. **Holomorphy.** Θ and Θ9 are holomorphic at every cusp (Ligozat orders ≥ 0). Θ_R and Θ9_R are finite sums of
     their translates, and translation permutes cusps, so they are holomorphic too. g_R is holomorphic at all 192
     cusp classes (exact principal-part test). The script asserts that the class of g is not identically zero.
  3. **Valence argument.** D = g_R ± (Θ_R/24 + Θ9_R/8) has every coefficient with exponent ≤ (3/2)·9216/12 = 1152 equal
     to 0, so D = 0 (valence argument applied to D²⁴).
- The formula was first noticed as a = ∓(H(4N) + 3H(4N/9))/2 in Hurwitz class numbers (Gauss: r₃(N) = 12H(4N) for
  N ≡ 1 mod 4).

**Sign (proved, using Legendre's three-square theorem).** N ≡ 1 (mod 4) is never 4^a(8b+7), so r₃(N) ≥ 1 and the sign
is −χ₈(N):
- N ≡ 9 (24) ⇒ N ≡ 1 (8) ⇒ a(n) < 0 for n ≡ 2 (6);
- N ≡ 21 (24) ⇒ N ≡ 5 (8) ⇒ a(n) > 0 for n ≡ 5 (6).

Both match the pattern.

## 3. Row `1^4 2^4 3^-2` (pattern `+--`, weight 3)

g(τ) = G(4τ) = η(4τ)⁴η(8τ)⁴/η(12τ)² = Σ_N b(N)q^N with b(4n+1) = a(n). By Gordon–Hughes–Newman, plus Ligozat for
holomorphy at all cusps, g ∈ M₃(Γ₀(144), χ₋₄). It is not pure Eisenstein (an exact fit by the 24 Eisenstein series
fails), so a cusp-form bound is needed.

**Decomposition (proved; `holo_row144.py`, exact arithmetic in ℚ(√−3)).**
1. **The span V.** V = span{T_m g : m = 1, 5, 7, 11, 13, 17, 19, 23, 25, 29} has dimension 10.
2. **Hecke stability.** For each of the 81 primes 5 ≤ p ≤ 431, T_p V ⊆ V. This is checked on coefficients 0..80, which
   is enough by Sturm: two forms in M₃(Γ₀(144), χ) agreeing to q⁷² are equal.
3. **Eigencomponents.** T = T₅ + T₇/10 has 10 distinct eigenvalues on V. So g = Σ_μ g_μ with each g_μ an eigenvector
   of every T_p, p ≤ 431.
4. **One eigensystem per component.** Take two normalized eigenforms of M₃(Γ₀(144), χ): newforms, or Eisenstein
   series E^{A,B}. If their T_p-eigenvalues agree for all primes p ≤ 432 with p ∤ 6, their 6-depleted series agree to
   q⁴³². Those series lie in M₃(Γ₀(864), χ), whose Sturm bound is 3·1728/12 = 432, so the eigenforms agree at every
   p ∤ 6.
   - Why level 864: depleting at p | 144 is F ↦ F − V_p U_p F. U_p preserves the level and V_p multiplies it by p, so
     depleting at 2 and then 3 stays within level 144·2·3 = 864. The reviewer notes that 144 would already suffice;
     864 is the safe choice. Hence each g_μ lies in a single anemic eigenspace. So for odd N = 3^b N′ with gcd(N′, 6) = 1:
   **b(N) = Σ_μ λ_μ(N′)·u_μ(b)**, where u_μ(b) = g_μ(3^b).
5. **Classification.** The Eisenstein systems of M₃(Γ₀(144), χ₋₄) are (1,χ₋₄), (χ₋₄,1), (χ₋₃,χ₁₂), (χ₁₂,χ₋₃), with
   T₅ = A(5) + 25B(5) = 26, 26, −26, −26 and T₇ = −48, 48, −48, 48.
   - 4 components have exactly these (T₅, T₇) pairs.
   - The other 6 have T₅ ∉ {±26}, so they are cuspidal. That they also satisfy |T₅| ≤ 10 (Deligne) is only a
     consistency check.
   - Two cusp systems have a_p = 0 for p = 7, 11, 19, 23 (CM by ℚ(i)).
   - Four have a_p ∈ √−3·ℤ for p ≡ 3 (mod 4).
6. **Eisenstein part.**
   - Eigenvalue: λ(N′) = σ^{A,B}(N′) = N′²B(N′)T₂(N′), with T₂(N′) = Σ_{e|N′} χ₋₄(e)/e².
   - Value at powers of 3: since the eigenspace is span{E^{A,B}(tτ)}, u(b) = Σ_{t∈{1,3,9}} y_t σ^{A,B}(3^b/t). Solving
     from u(0..2) gives y = (1/56, −3/7, −81/56) for (χ₋₄,1), (1/56, 3/7, −81/56) for (1,χ₋₄), and y₁ = 3/56 for
     both others; this was checked on u(3..8).
   - Hence b(N) = N′²T₂(N′)·W + s(N), where:
     - b = 0: W = 1/7 for N ≡ 1 (mod 12) and W = −1/14 for N ≡ 5 (mod 12);
     - b = 1: W = −4/7;
     - b ≥ 2: W = −((−1)^b + 27·9^{b−1}/7)/5. The code asserts this for b ≤ 59.

     Derivation: for b ≥ 1 only the pairs (1,χ₋₄) and (χ₋₄,1) contribute, since σ^{A,B}(3^j) = 0 for j ≥ 1 when
     A(3) = B(3) = 0. The pieces are:
     - σ^{1,χ₋₄}(3^j) = Σ_{i≤j}(−9)^i = (1 − (−9)^{j+1})/10, with weight B(N′) = χ₋₄(N′) = (−1)^b;
     - σ^{χ₋₄,1}(3^j) = (9^{j+1} + (−1)^j)/10, with weight B(N′) = 1.

     With the y-values above:
     - Σy = −1 for both pairs;
     - 81y₁ − 9y₃ + y₉ = −27/7 for (1,χ₋₄), and 81y₁ + 9y₃ + y₉ = −27/7 for (χ₋₄,1);
     - y₁ − y₃ + y₉ = −1 for (χ₋₄,1).

     Each pair then gives (1/10)(−(−1)^b − 27·9^{b−1}/7), and the two pairs add up to the formula. The reviewer
     confirmed it exactly for b ≤ 200.

     So the signs are +, −, − on n ≡ 0, 1, 2 (mod 3), as in the pattern.
7. **Cusp part.**
   - Deligne gives |λ_μ(N′)| ≤ d(N′)·N′.
   - Powers of 3: by Atkin–Lehner–Li, g_μ = Σ_t c_t f(tτ) for one newform f, and only t ∈ {1, 3, 9} reach odd 3-powers.
     - If 3 ∤ level(f), then a_f(3^j) satisfies x_{j+1} = a_f(3)x_j + 9x_{j−1}, with both roots of absolute value 3.
     - If 3 | level(f), then a_f(3^j) = a_f(3)^j with |a_f(3)| ≤ 3 (Li).
   - The case is identified from exact u(1..8). A candidate is kept only if it fits all of these values **and** is
     admissible:
     - case A needs a purely imaginary with |a| ≤ 6. By Deligne at 3 both roots have absolute value 3 and αβ = −9,
       so a = α − ᾱ;
     - case B needs |a| ≤ 3.

     The true structure always fits and is admissible, so it is never discarded. The bound is the maximum over the
     surviving candidates. In case A it is |u(b)| ≤ (2|u₂| + 6|u₁|)/√(36 + a²) · 3^{b−1}, from A = (u₂ − βu₁)/(α − β),
     B = (αu₁ − u₂)/(α − β), α − β = √(36 + a²).

     The filter matters here. For the two components with T₅ = −2, T₇ = ±4√−3, the data fit both case A with
     a = ∓4√−3, which is inadmissible since |a| = 4√3 > 6, and case B with a = ∓√−3. Only case B survives, consistent
     with Li's |a_f(3)| = √3.
   - Result:
     - four components have u(b) = 0 for b ≥ 1;
     - the two others have u(b) = u(2)a^{b−2} with |a| = √3.
   - Bounds: Σ_μ|u_μ(0)| = 1.232…, and Σ_μ|u_μ(b)| ≤ 0.990·3^b for b ≥ 1.
8. **Threshold.**
   - The inequalities used are T₂(N′) ≥ ∏_{p≥5}(1 − p⁻²) > 0.9118 and d(N′) ≤ 1.23·N′^{1/3} for gcd(N′, 6) = 1. The
     second holds because (e+1)/p^{e/3} ≤ 1 for p ≥ 8, and the factors at 5 and 7 are at most 1.170 and 1.046.
   - With these, the main term beats the cusp bound once N′ > (1.23ρ_b)^{3/2}, where ρ_b = Σ|u(b)|/(T₂min|W|).
   - Over all b this gives **N ≥ 114, i.e. n ≥ 29**. For b ≥ 59 every N′ ≥ 1 qualifies, since ρ_b falls by a factor of
     more than 2 per step.
   - The reviewer's independent check: over all N ≤ 1.7·10⁶ the main term beats the cusp remainder by a factor of at
     least 1.887 once N ≥ 114. The sign pattern holds up to n = 425000.
   - a(n) is checked exactly for n ≤ 250000.
- **Controls:**
  - Dropping the generator T₂₉g gives a 9-dimensional span, and then T₅V ⊄ V is detected (NOT PROVED).
  - PMAX = 101 is rejected by the Sturm-bound assert.
  - The reviewer's mutations also give NOT PROVED: trivial character, weight factor p¹, and a perturbed g(385).
  - The script asserts its hypotheses: BCOEF and PMAX against the Sturm bounds, the GHN conditions with
    character χ₋₄, and Ligozat holomorphy.

## 4. Controls for §1–§2 (all fail as they should)

- Eisenstein coefficient x₁ changed by 1/2: the constant-term and coefficient checks fail.
- Wrong character (trivial instead of χ₁₂): the multiplier check fails.
- θ³(5τ) in place of θ³: the multiplier check fails, because (5/d) is not trivial on Γ₀(2880) ∩ Γ₁(24).
- θ³(3τ): the multiplier passes, which is correct since (3/d) is trivial on Γ₁(24), but the coefficients fail.
- Wrong overall sign: the coefficient check fails.
- Exponential residue r = 0 of `1^5 2^2 3^-3`: the principal-part check fails at cusp 0 with λ = 1/72.
- The reviewer's mutation tests are in `review_holo/mutations.py`.

## 5. What is cited, not re-derived

- Diamond–Shurman, *A First Course in Modular Forms*:
  - Eisenstein series E_k^{ψ,φ}(tτ) ∈ M_k(Γ₀(uvt), ψφ): Thm 4.5.2 (k ≥ 3), Thm 4.6.2 (k = 2);
  - their T_p-eigenvalues ψ(p) + φ(p)p^{k−1};
  - Hecke operators with character (§5.3).
- Apostol, Thm 3.4 (eta transformation); Gordon–Hughes–Newman (eta-quotient character); Ligozat (orders at cusps).
- Sturm's bound, and the valence formula at level 1.
- Atkin–Lehner–Li newform theory (decomposition into oldspaces, strong multiplicity one) and Li's theorem on a_f(p)
  for p | level.
- Deligne's bound |a_f(n)| ≤ d(n)n^{(k−1)/2}; normality of Hecke operators on cusp forms.
- Legendre's three-square theorem.
- Not used in the proofs: Gauss's r₃/class-number relation.
