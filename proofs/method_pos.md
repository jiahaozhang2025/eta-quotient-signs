# Certified sign patterns for weight w ≥ 0: finite Farey dissection (2026-12-06)

Code: `scripts/certify_pos.py`. Batch: `scripts/batch_certify_pos.py` → `data/certify_w_pos.csv`.
Numerical validation (not part of the proof): `scripts/validate_pos.py`.

Notation is as in `method.md`:
- F = Σ a(n)qⁿ = ∏ f_d^{e_d}, weight w = Σe/2, ν = 1 − w, α = Σde/24, N = n + α.
- The cusp expansion at h/k (method.md §1, reviewed) is

  F(q)q^{−n} = e^{−2πinh/k} ψ_{h,k} z^{−w} e^{2πNz/k} Σ_t C_t(h,k) e^{2πμ_t/(kz)},  with q = e^{2πi(h+iz)/k}, Re z > 0,

  where |ψ_{h,k}| = ρ_k, C_t = c_t e^{2πiΘ_t}, μ_t = Δ(k)/24 − J_t, and z^{−w} is the principal branch.
- Terms with μ_t > 0 are *principal*; the rest form R_{h,k}(z).

Unlike the original weight ≤ −1/2 certificates of `method.md`, **nothing here uses Zuckerman's exact formula**.
(Since 2026-12-07 the weight ≤ −1/2 rows are also certified this way: `method_neg_finite.md`.) The argument uses only
Cauchy's formula, the transformation law above and Schläfli's integral for I. This is BHHK §5, which treats one
weight-2 case, generalized and made automatic.

## 1. Dissection (proved, standard)
Fix parameters r, s > 0. Let ρ = r/N and Q = ⌊√(N/s)⌋ ≥ 1, and assume N ≥ s.
- By Cauchy, a(n) = ∫_0^1 F(e^{2πi(θ+iρ)}) e^{−2πin(θ+iρ)} dθ.
- Split [0,1) into the Farey arcs of order Q: for h/k with k ≤ Q, θ = h/k + φ with −θ' ≤ φ ≤ θ''.
- θ' = 1/(k(k+k₁)) and θ'' = 1/(k(k+k₂)), where k₁, k₂ are the neighbours' denominators. From Q < k + kᵢ ≤ 2Q:
  1/(2kQ) ≤ θ', θ'' ≤ 1/(k(Q+1)).
- With z = k(ρ − iφ), so Re z = x₀ := kρ, the arc becomes the vertical segment
  V = [x₀ − iy₁, x₀ + iy₂], with y₁ = kθ'', y₂ = kθ' and 1/(2Q) ≤ yᵢ ≤ 1/(Q+1). Here dz = −ik dφ: as φ increases, z runs down V, so ∫ over the arc in φ equals (1/(ik)) ∫_V dz with V traversed upward.

So

  a(n) = Σ_{k≤Q} Σ_{h mod k}^* e^{−2πinh/k} ψ_{h,k} (1/(ik)) ∫_V z^{−w} e^{Az} [Σ_{t principal} C_t e^{B_t/z} + R_{h,k}(z)] dz,

with A = 2πN/k and B_t = 2πμ_t/k.

## 2. Principal terms: Hankel completion (proved)
**Lemma A (Schläfli's integral).** Let H be a loop from −∞ below the real axis, around 0 counterclockwise, back to
−∞ above. For A, B > 0 and any real w,

  (1/2πi) ∫_H z^{−w} e^{Az + B/z} dz = (A/B)^{(w−1)/2} I_{w−1}(2√(AB)).

This is Watson §6.22 (1), with the substitution t = Az; BHHK use it the same way in Lemma 5.1.
*Computer-checked:* mpmath quadrature on the contour below agrees to 12 digits for w ∈ {0, ½, 1, 3/2, 2, 5/2}.

Deform H into L₁ ∪ V ∪ L₂, where L₁ runs from −∞ − iy₁ to x₀ − iy₁ and L₂ from x₀ + iy₂ to −∞ + iy₂. The integrand is
analytic off (−∞, 0], and e^{Az} decays as Re z → −∞.

Bound on L₂ (L₁ is the same):
- |z| ≥ y₂ ≥ 1/(2Q), so |z^{−w}| ≤ (2Q)^w (since w ≥ 0).
- For Re z ≤ 0, Re(1/z) ≤ 0, so |e^{B/z}| ≤ 1.
- For 0 < Re z ≤ x₀, Re(1/z) ≤ x₀/y₂² ≤ 4kρQ², so |e^{B/z}| ≤ e^{8πμρQ²} ≤ e^{8πμ r/s}.
- Hence |∫_{L₂}| ≤ (2Q)^w (1/A)[1 + e^{8πμ r/s}(e^{2πr} − 1)], using Ax₀ = 2πr.

Therefore, with T_{k,t}(N) := (2π/k)(μ_t/N)^{ν/2} I_{w−1}(4π√(μ_t N)/k) and K_{k,t}(n) as in method.md §2:

  Σ_h e^{−2πinh/k} ψ C_t (1/(ik)) ∫_V z^{−w} e^{Az+B_t/z} dz = K_{k,t}(n) T_{k,t}(N) + ε,

  |ε| ≤ φ(k) ρ_k |c_t| (2Q)^w/(πN) · [1 + e^{8πμ_t r/s}(e^{2πr} − 1)].

Summing over k ≤ Q and over all principal t, with φ(k) ≤ k:

  **E_P ≤ (2Q)^w/(πN) · S_max · Q(Q+1)/2**,  where S(g) = Σ_{t principal at g} ρ_g |c_t| [1 + e^{8πμ_t r/s}(e^{2πr} − 1)] and S_max = max_{g | L} S(g).

## 3. Non-principal part (proved)
On V,

  Re(1/z) = x₀/(x₀² + y²) ≥ kρ/(k²ρ² + (Q+1)^{−2}) ≥ k · m,  where m := rs/(r² + s²).

This uses k ≤ Q ≤ √(N/s) < Q + 1. So for μ_t ≤ 0, |e^{2πμ_t/(kz)}| ≤ e^{2πmμ_t}, and

  |R_{h,k}(z)| ≤ B'(g) := Σ_{μ_t ≤ 0} |c_t| e^{2πmμ_t}.

B'(g) is bounded by coefficientwise majorants:
- (x;x)^e ≪ (−x;x)^e for e > 0, and (x;x)^e has positive coefficients for e < 0.
- So B'(g) ≤ e^{2πmΔ/24} [∏_d M_d(e^{−2πm g_d²/d}) − Σ_{t principal} |c_t| e^{−2πmJ_t}].
- The infinite products are evaluated in Arb with rigorous tail bounds.

Hence

  **E_R ≤ e^{2πr} B_max Σ_{k≤Q} J_w(k)**,  where J_w(k) := ∫_{−1/(Q+1)}^{1/(Q+1)} (x₀² + y²)^{−w/2} dy and B_max = max_g ρ_g B'(g).

J_w(k) is bounded as follows:
- w = 0: J ≤ 2/(Q+1).
- 0 < w < 1: J ≤ 2(Q+1)^{w−1}/(1−w).
- w = 1: J ≤ 2 log(2/((Q+1)x₀) + 1).
- w > 1: J ≤ x₀^{1−w} √π Γ((w−1)/2)/Γ(w/2).

In `f_terms`, the sum over k is bounded further by elementary inequalities: log(1+u) ≤ 2√u, log Q ≤ 2√Q,
Σk^{1−w} ≤ Q^{2−w}/(2−w) for 1 < w < 2, and Σk^{1−w} ≤ ζ(w−1) ≤ 1 + 1/(w−2) for w > 2.

## 4. Bessel bounds (proved)
**Upper bound** (Lemma B): I_{w−1}(y) ≤ C_w e^y/√(2πy) for all y > 0, where:
- C_w = 1 for orders ≥ ½, and for w = 0 (since I_{−1} = I_1), by (U) of method.md §3;
- C_{1/2} = 2, since I_{−1/2}(y) = √(2/(πy)) cosh y;
- C_1 = π/2, from I_0(y) = (1/π)∫_0^π e^{y(1 − 2sin²(θ/2))} dθ and sin(θ/2) ≥ θ/π.

**Lower bound** for the main term:
- order ≥ ½ (and w = 0): (L) of method.md §3, applied to the order |w − 1|;
- w = ½: I_{−1/2}(x) ≥ e^x/√(2πx);
- w = 1: I_0(x) ≥ erf(π√(x/2)) e^x/√(2πx), using sin(θ/2) ≤ θ/2.

## 5. Certificate (proved inequality chain; constants in Arb)
For a residue subclass, take the main group (rate R² = μ/k², combined Kloosterman value Λ) chosen exactly as in
method.md §4–5. Faster groups vanish exactly; exact cancellations are tested in cyclotomic arithmetic. Then

  a(n) = N^{−ν/2} Λ I_{w−1}(x) + (slower principal terms, k ≤ Q) + E_P + E_R,  with x = 4πR√N.

The main group must lie in the finite sum. So must every faster-group term that cancels only as a group (not termwise)
on the subclass: if some of its arcs were outside the sum, the surviving ones would no longer cancel. So the code
requires N ≥ s·k² for k the largest such modulus (review 3, finding 1). This requirement changed no certificate. The slower principal terms are bounded
in two ranges:
- k ≤ K₀ = 60: explicitly, with max |K| over the subclass (rigorous upper endpoints) and Lemma B.
- K₀ < k ≤ Q: per class (μ, |c|, ρ), by count ≤ Q ≤ √(N/s) times max(f(λx), f(4π√(μs))), where f(y) = e^y/√(2πy) and
  λ = √μ/((K₀+1)R) < 1. (f decreases on (0, ½] and increases after, so its maximum on an interval is at an endpoint.)

Dividing everything by the main-term lower bound N^{−ν/2}|Λ| ℓ e^x/√(2πx) gives f(N) ≤ Σ coef·x^b e^{−βx}/ℓ. The
threshold search, monotonicity (x ≥ b/β) and exact check below n₀ are then as in method.md §5.

## 6. Numerical validation (not part of the proof)
`validate_pos.py` computes the finite main sum S_Q(n) over *all* principal terms with k ≤ Q and compares it with the
exact a(n). |a(n) − S_Q(n)| ≤ E_P + E_R holds at n = 20, 100, 400 and 1500 for:
- `1^9 3^-5` (w = 2, BHHK Thm 1.4);
- `1^3 5^-1` (w = 1);
- `1^-2 2^7 3^-1 4^-4 5^1` (w = ½);
- `1^-1 2^2 3^-1` (w = 0).

The true error is between 10⁻⁶² and 10⁻⁴ of the bound, so the bounds are valid but loose.

## 7. Review and what is not verified
- **Independent adversarial review (2026-12-06), recorded in `review_findings.md`.** It found no gap affecting any certificate.
  - Finding 1 (latent gap): the arc requirement for faster groups that cancel only as a group; fixed in §5.
  - Fixes for the minor findings:
    - rigorous maximum of balls for S_max and B_max;
    - the §1 orientation wording;
    - the batch now cross-checks `zero_proofs.csv`.
  - After the fixes, `batch_certify_pos.py` was rerun: no n₀ or verdict changed.
- Not reviewed: the reused `certify.Row` code (Kloosterman sums, subclass coverage), which was reviewed in the first
  review for weight ≤ −1/2; and the per-arc test at (r, s) = (1/8, 2), which needs more than 70 digits.
- This method cannot decide residues with no principal term (polynomial growth). Those three rows are handled in
  `holomorphic_residues.md`.
