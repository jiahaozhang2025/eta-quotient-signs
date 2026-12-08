# Weight w ≤ −1/2 without Zuckerman: the finite Farey dissection at negative weight (2026-12-07)

Code: `scripts/certify_neg_finite.py` (class `RowNeg`, a subclass of `certify_pos.RowPos`).
Batch: `scripts/batch_certify_neg_finite.py` → `data/certify_w_neg_finite.csv` (log `data/certify_w_neg_finite.log`).
Computer checks (not part of the proof): `scripts/validate_neg.py`, `scripts/check_bessel_neg.py`.

This replaces the only use of Zuckerman's exact formula (`method.md`, `certify.py`). Everything below follows
`method_pos.md` (reviewed) step by step. Only the places where w ≥ 0 was used change, and those are given in full.
Write a := −w > 0, so ν = 1 − w = 1 + a ≥ 3/2. Notation is as in `method_pos.md`: N = n + α,
Q = ⌊√(N/s)⌋, ρ = r/N, X = √N.

## 0. What is unchanged (proved, reviewed in `method_pos.md`)
These steps never use the sign of w:
- the Cauchy integral and the Farey dissection (§1);
- the cusp expansion and the split into principal terms and R_{h,k};
- Schläfli's integral (Lemma A), stated there for any real w.
- The lower bound Re(1/z) ≥ k·m on every arc V (m = rs/(r²+s²)) and the coefficientwise majorant for B′(g) (§3).
- The main-term selection, the exact vanishing tests, the subclasses and the kreq requirement N ≥ s·kreq² (§5).
- The threshold search (`RowPos.N0_for`, reused unchanged).

**Lemma A at negative w.** The loop integral equals (A/B)^{(w−1)/2} I_{w−1}(2√(AB)) with the **negative** order
w − 1 = −ν. The Hankel-loop representation of I_μ holds for every μ, because the loop avoids 0.
*Computer-checked* (`check_bessel_neg.py`): mpmath quadrature on the contour L₁ ∪ V ∪ L₂ matches to relative error
4·10⁻¹⁶ for w ∈ {−1/2, −1, −3/2, −2, −5/2, −7/2, −15/2} and three (A, B, x₀, y₁, y₂) each. With small AB the
I_{1−w} form differs visibly. For example, at w = −5/2, A = 1, B = 0.3 the loop gives −0.9407, while the I_{1−w}
form gives 0.0014. So the order really is w − 1.

## 1. Bessel functions of negative order (proved from DLMF)
- DLMF 10.27.1: I_{−n} = I_n for integer n.
- DLMF 10.27.2: I_{−ν}(y) = I_ν(y) + (2/π) sin(νπ) K_ν(y).
- DLMF 10.47.9 with 10.49.12 and 10.49.1: for ν = m + 1/2,
  K_{m+1/2}(y) = √(π/(2y)) e^{−y} P_m(y), where P_m(y) = Σ_{j=0}^m (m+j)!/(j!(m−j)!) (2y)^{−j}.
  *Computer-checked* to 36 digits for m ≤ 8.

P_m has positive coefficients in 1/y, so it is decreasing in y > 0. Hence e^{−2y}P_m(y) is decreasing too.

Write I_{w−1} = I_{−ν}.
- **Integer w.** I_{w−1} = I_ν. Then (U) and (L) of `method.md` §3 (for ν ≥ 1/2) apply unchanged, and C_w = 1.
- **Half-integer w.** Write ν = m + 1/2 with m ≥ 1. Then (2/π)K_ν(y) = e^y/√(2πy) · 2e^{−2y}P_m(y), so:
  - **upper:** |I_{w−1}(y)| ≤ I_ν(y) + (2/π)K_ν(y) ≤ e^y/√(2πy) · C_w for y ≥ y_min, where
    C_w = 1 + 2e^{−2y_min}P_m(y_min);
  - **lower:** for x ≥ x₀ ≥ 1, I_{w−1}(x) ≥ I_ν(x) − (2/π)K_ν(x) ≥ e^x/√(2πx) · [ℓ_L(x₀) − 2e^{−2x₀}P_m(x₀)].
    Here ℓ_L is (L) of `method.md` §3, which increases in x₀, and the subtracted term decreases. So the bracket is
    increasing, as `N0_for` requires.
    Both bounds use only |sin(νπ)| = 1. The code subtracts the K term whatever the sign of sin(νπ) = (−1)^m;
    for m even the term is actually positive, so there the subtraction is valid but loose.

**y_min.** Every Bessel argument of a principal term inside the Farey sum is y = 4π√(μN)/k with k ≤ Q ≤ √(N/s).
So y ≥ 4π√(μs) ≥ y_min := 4π√(μ_min s), where μ_min is the least principal μ over all classes g | L.
The bound C_w is used only for such terms. In (a) of `method_pos.md` §5, terms with Q < k ≤ K₀ are not in the sum,
and including them only enlarges the bound.

## 2. Principal terms: the Hankel rays (proved; replaces `method_pos.md` §2, "Bound on L₂")
On L₂ = {x + iy₂ : −∞ < x ≤ x₀}, with |z^{−w}| = |z|^a:
- **x ≤ 0.** Here |z| ≤ |x| + y₂ and |e^{B/z}| ≤ 1, since Re(1/z) ≤ 0. Also (u + y)^a ≤ c_a(u^a + y^a) with
  c_a = max(1, 2^{a−1}): subadditivity of t^a for a ≤ 1, convexity for a ≥ 1. So
  ∫_{−∞}^0 |z|^a e^{Ax} dx ≤ c_a(Γ(a+1)A^{−a−1} + y₂^a/A).
- **0 < x ≤ x₀.** Here |z|² ≤ x₀² + y₂², and |e^{B/z}| ≤ e^{8πμ r/s} exactly as in `method_pos.md`. So this part is
  ≤ (x₀² + y₂²)^{a/2} e^{8πμr/s}(e^{2πr} − 1)/A.
- **Sizes.** A = 2πN/k ≥ 2π√(sN). Also y₂ ≤ 1/(Q+1) < √(s/N), and x₀ = kr/N ≤ r/√(sN). Hence
  x₀² + y₂² ≤ (r²/s + s)/N.

So |∫_{L₂}| ≤ (k/(2πN)) N^{−a/2} D_t, with

  D_t = c_a[Γ(a+1)(2π√s)^{−a} + s^{a/2}] + Z·e^{8πμ_t r/s}(e^{2πr} − 1),  where Z := (r²/s + s)^{a/2}.

L₁ is the same. Each (h, k, t) contributes at most ρ_k|c_t|·(1/k)·2·(k/(2πN))N^{−a/2}D_t. Summing over h (φ(k) ≤ k),
over t and over k ≤ Q (Σk ≤ Q(Q+1)/2 ≤ (X²/s + X/√s)/2):

  **E_P ≤ S′_max/(2π) · X^{−a}(1/s + 1/(√s X))**,  where S′(g) = Σ_{t principal at g} ρ_g|c_t|D_t and S′_max = max_g S′(g).

## 3. Non-principal part (proved; replaces the J_w bounds of `method_pos.md` §3)
On V, |z|² = x₀² + y² ≤ x₀² + (Q+1)^{−2} ≤ Z^{2/a}/N, so

  J(k) := ∫_{−y₁}^{y₂} |z|^a dy ≤ (2/(Q+1)) Z N^{−a/2},

and **E_R ≤ e^{2πr}B_max Σ_{k≤Q} J(k) ≤ 2e^{2πr} B_max Z X^{−a}**.

## 4. Certificate (proved inequality chain; constants in Arb)
The main term is N^{−ν/2} Λ I_{w−1}(x) with x = 4πR√N. Dividing every error by its lower bound
N^{−ν/2}|Λ| ℓ(x) e^x/√(2πx), i.e. multiplying by X^{ν} = X^{1+a}:
- (a), (b), the slower principal terms: exactly as in `method_pos.md` §5, with C_w from §1.
- (c), E_P: (S′_max/(2π))(X/s + 1/√s).
- (d), E_R: 2e^{2πr}B_max Z · X.

Each piece has the form coef·x^b e^{−βx}. `N0_for` then finds N₀ such that, for all N ≥ N₀:
- the sum is below 1;
- every term is decreasing (x ≥ b/β);
- x ≥ 1 and ℓ > 0;
- N ≥ s·kreq².

Below N₀ the sign is checked exactly from the coefficients (n ≤ 10⁴, `data/rows_v2025_10000.csv`). Every row's
n₀ is at most 6454 (§6), so this covers all of them.

**Zero residues.** Rows with listed zeros keep their proofs in `zero_proof.py` (modularity, Sturm bound;
`zero_proofs.csv`). Those never used Zuckerman. The batch requires them to be PROVED there.

## 5. Numerical validation (not part of the proof)
`validate_neg.py` computes the finite sum S_Q(n) over all principal terms with k ≤ Q, using I_{w−1}, at 500 bits.
It asserts |a(n) − S_Q(n)| < E_P + E_R, using the bounds of §2–3 before the cruder Q ≤ X/√s steps.
Tested for:
- 1^-1 (w = −1/2);
- 1^-2 and 1^-3 2^1 (w = −1);
- 1^-3 2^-2 3^1 (w = −2);
- 1^-5 (w = −5/2);
- 1^-9 2^2 (w = −7/2);

each at n = 20, 100, 400 and 1500. The true error is between 5·10⁻⁶ and 2.4·10⁻² of the bound.
At the first attempt, 200-bit Kloosterman sums gave a false violation at n = 1500, where a(n) ≈ 10⁶³; the script now
asserts that the ball radius is negligible.

**This validation checks only the size of the bounds.** It cannot tell the Bessel orders apart: the sum with I_{1−w}
in place of I_{w−1} also meets the bound in every run (review 6, finding 5). The evidence for the order w − 1 is
Lemma A, through the termwise Hankel argument recorded in review 6, together with `check_bessel_neg.py`, which does
separate the orders.

## 6. Results and status
- Batch (`data/certify_w_neg_finite.csv`): **all 199 open rows and all 26 JYZ control rows are PROVED.**
  - n₀ ≤ 6454, median 292 over the 199 open rows (287 over all 225); the largest is `1^3 2^2 3^-6 4^-9 5^-5` (w = −15/2) at (r, s) = (1/2, 4).
  - Everything is covered by the exact check to 10⁴. The run takes about 4 minutes (253 s).
  - n₀ is typically about 7 times the Zuckerman-based n₀ (at most 27 times). This is the price of the finite
    error terms.
- At (r, s) = (1/2, 2) that row has n₀ = 15811. The explicit term (a) dominates there, through
  C_w = 1 + 2e^{−2y_min}P_8(y_min) ≈ 1.5·10⁴, and s = 4 raises y_min. Before (1/2, 4) was added to the grid, its sign
  was checked exactly to n = 32768 (`scripts/exact_check_ext.py`, `data/exact_check_ext.log`, every coefficient
  cross-checked mod three primes by the log-derivative recurrence). That check is now redundant.
- The kreq requirement exceeds the main modulus in 23 subclasses of 6 rows. It never binds there: N₀ ≥ 114 while
  s·kreq² ≤ 16.
- **Independent adversarial review (review 6, 2026-12-07; `review_neg_finite.md`): no gap.**
  - The reviewer re-derived §1–4 and recomputed the constants independently in mpmath.
  - Quadrature tests of the ray and arc bounds: worst ratio 0.92.
  - A pointwise test of the whole inequality chain at 45,768 (n, subclass) points: max ratio 0.985.
  - Reruns at 7 parameter sets: no row flips.
  - An independent multimodular exact sign check of all 225 rows to n = 10001.
  - One latent finding (a batch-note bug; the kreq requirement itself was enforced) and five minor ones. All are
    fixed: the note, the grid point (1/2, 4), and the wording here.
